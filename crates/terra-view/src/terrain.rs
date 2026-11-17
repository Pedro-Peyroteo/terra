//! GPU side of the viewer: draws the terrain into an offscreen texture that
//! the UI then shows as an image.

use crate::sim::Snapshot;
use bytemuck::{Pod, Zeroable};
use egui_wgpu::wgpu;
use glam::{Mat4, Vec3, Vec4};

/// Format of the offscreen colour target (what egui expects of user textures).
const TARGET_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8Unorm;
const DEPTH_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;
const CELL_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba32Float;
const SAMPLES: u32 = 4;
const MAX_LAYERS: usize = 16;
/// Background, already sRGB-encoded like everything else in the target.
const BACKGROUND: wgpu::Color = wgpu::Color { r: 0.075, g: 0.085, b: 0.105, a: 1.0 };

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ColorMode {
    Rock,
    Elevation,
    Erosion,
    Plain,
    Rainfall,
    Deposits,
    PlateMotion,
}

impl ColorMode {
    pub const ALL: [ColorMode; 7] = [
        ColorMode::Rock,
        ColorMode::Elevation,
        ColorMode::Erosion,
        ColorMode::Rainfall,
        ColorMode::Deposits,
        ColorMode::PlateMotion,
        ColorMode::Plain,
    ];

    pub fn label(self) -> &'static str {
        match self {
            ColorMode::Rock => "Rock type",
            ColorMode::Elevation => "Elevation",
            ColorMode::Erosion => "Erosion rate",
            ColorMode::Plain => "Plain relief",
            ColorMode::Rainfall => "Rainfall",
            ColorMode::Deposits => "Deposit thickness",
            ColorMode::PlateMotion => "Plate motion",
        }
    }
}

/// Display options that do not affect the simulation.
#[derive(Clone, Copy)]
pub struct View {
    pub color_mode: ColorMode,
    pub rivers: bool,
    pub exaggeration: f32,
}

impl Default for View {
    fn default() -> Self {
        Self { color_mode: ColorMode::Rock, rivers: true, exaggeration: 5.0 }
    }
}

/// Orbit camera. Distances are in kilometres; y is up.
#[derive(Clone, Copy)]
pub struct Camera {
    pub target: Vec3,
    pub yaw: f32,
    pub pitch: f32,
    pub distance: f32,
}

impl Camera {
    /// A three-quarter view that fits a terrain `extent_km` wide.
    pub fn framing(extent_km: f32) -> Self {
        Self { target: Vec3::ZERO, yaw: 0.6, pitch: 0.75, distance: extent_km * 1.7 }
    }

    fn eye(&self) -> Vec3 {
        let (sp, cp) = self.pitch.sin_cos();
        let (sy, cy) = self.yaw.sin_cos();
        self.target + self.distance * Vec3::new(cp * sy, sp, cp * cy)
    }

    pub fn view_proj(&self, aspect: f32) -> Mat4 {
        // Right-handed look-at: camera looks down -z in view space.
        let eye = self.eye();
        let forward = (self.target - eye).normalize();
        let side = forward.cross(Vec3::Y).normalize();
        let up = side.cross(forward);
        let view = Mat4::from_cols(
            Vec4::new(side.x, up.x, -forward.x, 0.0),
            Vec4::new(side.y, up.y, -forward.y, 0.0),
            Vec4::new(side.z, up.z, -forward.z, 0.0),
            Vec4::new(-side.dot(eye), -up.dot(eye), forward.dot(eye), 1.0),
        );

        // Perspective projection to wgpu clip space (depth 0 at near, 1 at far).
        let (near, far) = (self.distance * 0.02, self.distance * 20.0);
        // In a narrow viewport, widen the view so the terrain still fits
        // side to side.
        let aspect = aspect.max(0.01);
        let focal = (aspect / 1.6).min(1.0) / (0.5 * 40f32.to_radians()).tan();
        let proj = Mat4::from_cols(
            Vec4::new(focal / aspect.max(0.01), 0.0, 0.0, 0.0),
            Vec4::new(0.0, focal, 0.0, 0.0),
            Vec4::new(0.0, 0.0, far / (near - far), -1.0),
            Vec4::new(0.0, 0.0, near * far / (near - far), 0.0),
        );
        proj * view
    }

    /// Rotate around the target; arguments are pointer movement in points.
    pub fn orbit(&mut self, dx: f32, dy: f32) {
        self.yaw -= dx * 0.006;
        self.pitch = (self.pitch + dy * 0.006).clamp(0.05, 1.55);
    }

    /// Slide the target across the ground plane.
    pub fn pan(&mut self, dx: f32, dy: f32) {
        let (sy, cy) = self.yaw.sin_cos();
        let right = Vec3::new(cy, 0.0, -sy);
        let forward = Vec3::new(-sy, 0.0, -cy);
        let scale = self.distance * 0.0012;
        self.target += (-dx * right + dy * forward) * scale;
    }

    pub fn zoom(&mut self, scroll: f32) {
        self.distance = (self.distance * (-scroll * 0.0015).exp()).clamp(1.0, 5000.0);
    }
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Uniforms {
    view_proj: [[f32; 4]; 4],
    grid: [f32; 4],
    shading: [f32; 4],
    light: [f32; 4],
    layer_colors: [[f32; 4]; MAX_LAYERS],
}

struct Cells {
    texture: wgpu::Texture,
    extras: wgpu::Texture,
    bind_group: wgpu::BindGroup,
    nx: u32,
    ny: u32,
    dx_km: f32,
    elevation: (f32, f32),
    sea_level: f32,
    layer_colors: [[f32; 4]; MAX_LAYERS],
}

struct Target {
    width: u32,
    height: u32,
    resolve: wgpu::Texture,
    resolve_view: wgpu::TextureView,
    msaa_view: wgpu::TextureView,
    depth_view: wgpu::TextureView,
}

pub struct Terrain {
    pipeline: wgpu::RenderPipeline,
    layout: wgpu::BindGroupLayout,
    uniforms: wgpu::Buffer,
    cells: Option<Cells>,
    target: Option<Target>,
}

impl Terrain {
    pub fn new(device: &wgpu::Device) -> Self {
        // A per-cell data texture, read by index in the vertex shader.
        let cell_texture = |binding| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::VERTEX,
            ty: wgpu::BindingType::Texture {
                sample_type: wgpu::TextureSampleType::Float { filterable: false },
                view_dimension: wgpu::TextureViewDimension::D2,
                multisampled: false,
            },
            count: None,
        };
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("terrain shader"),
            source: wgpu::ShaderSource::Wgsl(include_str!("terrain.wgsl").into()),
        });
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("terrain bindings"),
            entries: &[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                cell_texture(1),
                cell_texture(2),
            ],
        });
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("terrain pipeline layout"),
            bind_group_layouts: &[Some(&layout)],
            immediate_size: 0,
        });
        let pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("terrain pipeline"),
            layout: Some(&pipeline_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs"),
                compilation_options: Default::default(),
                buffers: &[],
            },
            primitive: wgpu::PrimitiveState::default(),
            depth_stencil: Some(wgpu::DepthStencilState {
                format: DEPTH_FORMAT,
                depth_write_enabled: Some(true),
                depth_compare: Some(wgpu::CompareFunction::Less),
                stencil: Default::default(),
                bias: Default::default(),
            }),
            multisample: wgpu::MultisampleState { count: SAMPLES, ..Default::default() },
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs"),
                compilation_options: Default::default(),
                targets: &[Some(wgpu::ColorTargetState {
                    format: TARGET_FORMAT,
                    blend: None,
                    write_mask: wgpu::ColorWrites::ALL,
                })],
            }),
            multiview_mask: None,
            cache: None,
        });
        let uniforms = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("terrain uniforms"),
            size: std::mem::size_of::<Uniforms>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        Self { pipeline, layout, uniforms, cells: None, target: None }
    }

    /// Send a snapshot's per-cell data to the GPU.
    pub fn upload(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, snapshot: &Snapshot) {
        let (nx, ny) = (snapshot.nx as u32, snapshot.ny as u32);
        let size = wgpu::Extent3d { width: nx, height: ny, depth_or_array_layers: 1 };
        if !self.cells.as_ref().is_some_and(|c| c.nx == nx && c.ny == ny) {
            let create = |label| {
                device.create_texture(&wgpu::TextureDescriptor {
                    label: Some(label),
                    size,
                    mip_level_count: 1,
                    sample_count: 1,
                    dimension: wgpu::TextureDimension::D2,
                    format: CELL_FORMAT,
                    usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
                    view_formats: &[],
                })
            };
            let (texture, extras) = (create("terrain cells"), create("terrain extras"));
            let view = texture.create_view(&Default::default());
            let extras_view = extras.create_view(&Default::default());
            let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("terrain bind group"),
                layout: &self.layout,
                entries: &[
                    wgpu::BindGroupEntry {
                        binding: 0,
                        resource: self.uniforms.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 1,
                        resource: wgpu::BindingResource::TextureView(&view),
                    },
                    wgpu::BindGroupEntry {
                        binding: 2,
                        resource: wgpu::BindingResource::TextureView(&extras_view),
                    },
                ],
            });
            self.cells = Some(Cells {
                texture,
                extras,
                bind_group,
                nx,
                ny,
                dx_km: 1.0,
                elevation: (0.0, 1.0),
                sea_level: 0.0,
                layer_colors: [[0.5, 0.5, 0.5, 1.0]; MAX_LAYERS],
            });
        }
        let cells = self.cells.as_mut().unwrap();
        cells.dx_km = (snapshot.dx / 1000.0) as f32;
        cells.elevation =
            (snapshot.stats.min_elevation as f32, snapshot.stats.max_elevation as f32);
        cells.sea_level = snapshot.sea_level as f32;
        for (slot, layer) in cells.layer_colors.iter_mut().zip(&snapshot.layers) {
            *slot = [layer.color[0], layer.color[1], layer.color[2], 1.0];
        }
        for (texture, data) in [(&cells.texture, &snapshot.cells), (&cells.extras, &snapshot.extras)] {
            queue.write_texture(
                wgpu::TexelCopyTextureInfo {
                    texture,
                    mip_level: 0,
                    origin: wgpu::Origin3d::ZERO,
                    aspect: wgpu::TextureAspect::All,
                },
                bytemuck::cast_slice(data),
                wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(nx * 16),
                    rows_per_image: Some(ny),
                },
                size,
            );
        }
    }

    /// Make the offscreen target `width` by `height` pixels. Returns true if
    /// it had to be recreated, in which case its view must be re-registered.
    pub fn resize(&mut self, device: &wgpu::Device, width: u32, height: u32) -> bool {
        let (width, height) = (width.clamp(1, 8192), height.clamp(1, 8192));
        if self.target.as_ref().is_some_and(|t| t.width == width && t.height == height) {
            return false;
        }
        let texture = |label, format, sample_count, usage| {
            device.create_texture(&wgpu::TextureDescriptor {
                label: Some(label),
                size: wgpu::Extent3d { width, height, depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count,
                dimension: wgpu::TextureDimension::D2,
                format,
                usage,
                view_formats: &[],
            })
        };
        let attachment = wgpu::TextureUsages::RENDER_ATTACHMENT;
        let resolve = texture(
            "terrain target",
            TARGET_FORMAT,
            1,
            attachment | wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_SRC,
        );
        let msaa = texture("terrain msaa", TARGET_FORMAT, SAMPLES, attachment);
        let depth = texture("terrain depth", DEPTH_FORMAT, SAMPLES, attachment);
        self.target = Some(Target {
            width,
            height,
            resolve_view: resolve.create_view(&Default::default()),
            msaa_view: msaa.create_view(&Default::default()),
            depth_view: depth.create_view(&Default::default()),
            resolve,
        });
        true
    }

    /// The finished image, for showing in the UI.
    pub fn target_view(&self) -> Option<&wgpu::TextureView> {
        self.target.as_ref().map(|t| &t.resolve_view)
    }

    /// Render the current terrain into the offscreen target.
    pub fn draw(&self, device: &wgpu::Device, queue: &wgpu::Queue, camera: &Camera, view: &View) {
        let Some(target) = &self.target else { return };
        let mut encoder = device.create_command_encoder(&Default::default());
        {
            let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("terrain pass"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &target.msaa_view,
                    depth_slice: None,
                    resolve_target: Some(&target.resolve_view),
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(BACKGROUND),
                        store: wgpu::StoreOp::Discard,
                    },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &target.depth_view,
                    depth_ops: Some(wgpu::Operations {
                        load: wgpu::LoadOp::Clear(1.0),
                        store: wgpu::StoreOp::Discard,
                    }),
                    stencil_ops: None,
                }),
                timestamp_writes: None,
                occlusion_query_set: None,
                multiview_mask: None,
            });
            if let Some(cells) = &self.cells {
                let aspect = target.width as f32 / target.height as f32;
                let uniforms = Uniforms {
                    view_proj: camera.view_proj(aspect).to_cols_array_2d(),
                    grid: [cells.nx as f32, cells.ny as f32, cells.dx_km, view.exaggeration],
                    shading: [
                        view.color_mode as u32 as f32,
                        if view.rivers { 1.0 } else { 0.0 },
                        cells.elevation.0,
                        cells.elevation.1,
                    ],
                    light: [-0.55, 0.65, -0.5, cells.sea_level],
                    layer_colors: cells.layer_colors,
                };
                queue.write_buffer(&self.uniforms, 0, bytemuck::bytes_of(&uniforms));
                pass.set_pipeline(&self.pipeline);
                pass.set_bind_group(0, &cells.bind_group, &[]);
                pass.draw(0..(cells.nx - 1) * (cells.ny - 1) * 6, 0..1);
            }
        }
        queue.submit([encoder.finish()]);
    }

    /// Read the target back as tightly packed RGBA8 rows (for screenshots).
    pub fn read_pixels(
        &self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
    ) -> Option<(u32, u32, Vec<u8>)> {
        let target = self.target.as_ref()?;
        let (width, height) = (target.width, target.height);
        let stride = (width * 4).next_multiple_of(wgpu::COPY_BYTES_PER_ROW_ALIGNMENT);
        let buffer = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("screenshot"),
            size: (stride * height) as u64,
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });
        let mut encoder = device.create_command_encoder(&Default::default());
        encoder.copy_texture_to_buffer(
            wgpu::TexelCopyTextureInfo {
                texture: &target.resolve,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            wgpu::TexelCopyBufferInfo {
                buffer: &buffer,
                layout: wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(stride),
                    rows_per_image: Some(height),
                },
            },
            wgpu::Extent3d { width, height, depth_or_array_layers: 1 },
        );
        queue.submit([encoder.finish()]);
        buffer.map_async(wgpu::MapMode::Read, .., |result| result.expect("map screenshot"));
        device.poll(wgpu::PollType::wait_indefinitely()).ok()?;
        let mapped = buffer.get_mapped_range(..).ok()?;
        let mut pixels = Vec::with_capacity((width * height * 4) as usize);
        for row in mapped.chunks(stride as usize) {
            pixels.extend_from_slice(&row[..(width * 4) as usize]);
        }
        Some((width, height, pixels))
    }
}
