// Terrain surface. The mesh is generated from the vertex index; heights and
// attributes come from a per-cell data texture, so advancing the simulation
// only means uploading one texture.

struct Uniforms {
    view_proj: mat4x4<f32>,
    // nx, ny, cell size (km), vertical exaggeration
    grid: vec4<f32>,
    // colour mode, river strength, min elevation (m), max elevation (m)
    shading: vec4<f32>,
    // direction toward the light (xyz)
    light: vec4<f32>,
    layer_colors: array<vec4<f32>, 16>,
};

@group(0) @binding(0) var<uniform> u: Uniforms;
// r: elevation (m), g: layer index, b: log10 drainage area (km²), a: erosion rate (m/Myr)
@group(0) @binding(1) var cells: texture_2d<f32>;

struct VsOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) normal: vec3<f32>,
    @location(1) rock: vec3<f32>,
    // elevation (m), log10 drainage area, erosion rate
    @location(2) attrs: vec3<f32>,
};

fn cell(c: vec2<i32>) -> vec4<f32> {
    let hi = vec2<i32>(i32(u.grid.x) - 1, i32(u.grid.y) - 1);
    return textureLoad(cells, clamp(c, vec2<i32>(0, 0), hi), 0);
}

@vertex
fn vs(@builtin(vertex_index) index: u32) -> VsOut {
    var corners = array<vec2<i32>, 6>(
        vec2<i32>(0, 0), vec2<i32>(0, 1), vec2<i32>(1, 0),
        vec2<i32>(1, 0), vec2<i32>(0, 1), vec2<i32>(1, 1),
    );
    let quads_x = u32(u.grid.x) - 1u;
    let quad = index / 6u;
    let c = vec2<i32>(i32(quad % quads_x), i32(quad / quads_x)) + corners[index % 6u];

    let here = cell(c);
    let dx = u.grid.z;
    let to_world = 0.001 * u.grid.w; // metres of elevation to exaggerated km
    let world = vec3<f32>(
        (f32(c.x) - 0.5 * (u.grid.x - 1.0)) * dx,
        here.x * to_world,
        (f32(c.y) - 0.5 * (u.grid.y - 1.0)) * dx,
    );

    let west = cell(c + vec2<i32>(-1, 0)).x;
    let east = cell(c + vec2<i32>(1, 0)).x;
    let north = cell(c + vec2<i32>(0, -1)).x;
    let south = cell(c + vec2<i32>(0, 1)).x;
    let slope = vec2<f32>(east - west, south - north) * to_world / (2.0 * dx);

    var out: VsOut;
    out.clip = u.view_proj * vec4<f32>(world, 1.0);
    out.normal = normalize(vec3<f32>(-slope.x, 1.0, -slope.y));
    out.rock = u.layer_colors[u32(here.y + 0.5)].rgb;
    out.attrs = vec3<f32>(here.x, here.z, here.w);
    return out;
}

fn ramp4(t: f32, a: vec3<f32>, b: vec3<f32>, c: vec3<f32>, d: vec3<f32>) -> vec3<f32> {
    let s = clamp(t, 0.0, 1.0) * 3.0;
    if s < 1.0 { return mix(a, b, s); }
    if s < 2.0 { return mix(b, c, s - 1.0); }
    return mix(c, d, s - 2.0);
}

@fragment
fn fs(in: VsOut) -> @location(0) vec4<f32> {
    let mode = u32(u.shading.x + 0.5);
    var base = in.rock;
    if mode == 1u {
        // Elevation: lowland green through tan and brown to pale summits.
        let t = (in.attrs.x - u.shading.z) / max(u.shading.w - u.shading.z, 1.0);
        base = ramp4(t,
            vec3<f32>(0.16, 0.30, 0.14), vec3<f32>(0.62, 0.56, 0.32),
            vec3<f32>(0.42, 0.28, 0.20), vec3<f32>(0.92, 0.92, 0.90));
    } else if mode == 2u {
        // Erosion rate on a log scale from 0.1 to 1000 m/Myr.
        let t = (log(max(in.attrs.z, 0.1)) / log(10.0) + 1.0) / 4.0;
        base = ramp4(t,
            vec3<f32>(0.10, 0.12, 0.25), vec3<f32>(0.20, 0.45, 0.50),
            vec3<f32>(0.85, 0.70, 0.20), vec3<f32>(0.80, 0.15, 0.10));
    } else if mode == 3u {
        base = vec3<f32>(0.55, 0.55, 0.55);
    }

    let n = normalize(in.normal);
    let lambert = max(dot(n, normalize(u.light.xyz)), 0.0);
    var color = base * (0.30 + 0.85 * lambert);

    // Rivers: fade in from about 3 km² of drainage area upward.
    let river = clamp((in.attrs.y - 0.5) / 2.0, 0.0, 1.0) * u.shading.y;
    color = mix(color, vec3<f32>(0.10, 0.28, 0.65), river);

    // The target is a plain 8-bit texture that egui treats as sRGB-encoded.
    return vec4<f32>(pow(color, vec3<f32>(1.0 / 2.2)), 1.0);
}
