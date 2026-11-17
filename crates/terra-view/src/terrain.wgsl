// Terrain surface. The mesh is generated from the vertex index; heights and
// attributes come from a per-cell data texture, so advancing the simulation
// only means uploading one texture.

struct Uniforms {
    view_proj: mat4x4<f32>,
    // nx, ny, cell size (km), vertical exaggeration
    grid: vec4<f32>,
    // colour mode, river strength, min elevation (m), max elevation (m)
    shading: vec4<f32>,
    // direction toward the light (xyz), sea level (w)
    light: vec4<f32>,
    layer_colors: array<vec4<f32>, 16>,
};

@group(0) @binding(0) var<uniform> u: Uniforms;
// r: elevation (m), g: layer index, b: log10 drainage area (km²), a: erosion rate (m/Myr)
@group(0) @binding(1) var cells: texture_2d<f32>;
// r: precipitation (m/yr), g: deposit thickness (m), b: plate motion (m/Myr),
// a: ice thickness (m), or -1 for sea
@group(0) @binding(2) var extras: texture_2d<f32>;

struct VsOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) normal: vec3<f32>,
    @location(1) rock: vec3<f32>,
    // elevation (m), log10 drainage area, erosion rate
    @location(2) attrs: vec3<f32>,
    // precipitation, deposit thickness, plate motion, ice thickness or -1
    @location(3) extra: vec4<f32>,
    // depth of sea water over the bed, m
    @location(4) water: f32,
};

fn cell(c: vec2<i32>) -> vec4<f32> {
    let hi = vec2<i32>(i32(u.grid.x) - 1, i32(u.grid.y) - 1);
    return textureLoad(cells, clamp(c, vec2<i32>(0, 0), hi), 0);
}

fn extra(c: vec2<i32>) -> vec4<f32> {
    let hi = vec2<i32>(i32(u.grid.x) - 1, i32(u.grid.y) - 1);
    return textureLoad(extras, clamp(c, vec2<i32>(0, 0), hi), 0);
}

// The surface drawn: the sea's surface where there is sea, else the land.
fn surface(c: vec2<i32>) -> f32 {
    let bed = cell(c).x;
    if extra(c).w < -0.5 {
        return max(bed, u.light.w);
    }
    return bed;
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
    let ground = surface(c);
    let dx = u.grid.z;
    let to_world = 0.001 * u.grid.w; // metres of elevation to exaggerated km
    let world = vec3<f32>(
        (f32(c.x) - 0.5 * (u.grid.x - 1.0)) * dx,
        ground * to_world,
        (f32(c.y) - 0.5 * (u.grid.y - 1.0)) * dx,
    );

    let west = surface(c + vec2<i32>(-1, 0));
    let east = surface(c + vec2<i32>(1, 0));
    let north = surface(c + vec2<i32>(0, -1));
    let south = surface(c + vec2<i32>(0, 1));
    let slope = vec2<f32>(east - west, south - north) * to_world / (2.0 * dx);

    var out: VsOut;
    out.clip = u.view_proj * vec4<f32>(world, 1.0);
    out.normal = normalize(vec3<f32>(-slope.x, 1.0, -slope.y));
    out.rock = u.layer_colors[u32(here.y + 0.5)].rgb;
    out.attrs = vec3<f32>(here.x, here.z, here.w);
    out.extra = extra(c);
    out.water = ground - here.x;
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
    } else if mode == 4u {
        // Rainfall from 0 to 2.5 m/yr: dry tan through green to deep blue.
        base = ramp4(in.extra.x / 2.5,
            vec3<f32>(0.70, 0.58, 0.34), vec3<f32>(0.42, 0.60, 0.26),
            vec3<f32>(0.12, 0.45, 0.50), vec3<f32>(0.06, 0.14, 0.55));
    } else if mode == 5u {
        // Deposit thickness on a log scale from 0.1 m to 1 km.
        let t = (log(max(in.extra.y, 0.1)) / log(10.0) + 1.0) / 4.0;
        base = ramp4(t,
            vec3<f32>(0.30, 0.30, 0.32), vec3<f32>(0.80, 0.72, 0.36),
            vec3<f32>(0.78, 0.40, 0.14), vec3<f32>(0.40, 0.10, 0.08));
    } else if mode == 6u {
        // Plate motion: sinking blue, still grey, rising red; +-20 m/Myr.
        let t = clamp(in.extra.z / 20.0, -1.0, 1.0);
        let still = vec3<f32>(0.55, 0.55, 0.55);
        if t < 0.0 {
            base = mix(still, vec3<f32>(0.10, 0.20, 0.70), -t);
        } else {
            base = mix(still, vec3<f32>(0.75, 0.12, 0.08), t);
        }
    }

    let n = normalize(in.normal);
    let lambert = max(dot(n, normalize(u.light.xyz)), 0.0);
    var color = base * (0.30 + 0.85 * lambert);

    // Ice: white, more solid where it is thicker.
    let ice = clamp(in.extra.w / 60.0, 0.0, 0.85);
    color = mix(color, vec3<f32>(0.90, 0.94, 0.98) * (0.55 + 0.5 * lambert), ice);

    // Sea: blue, darker where deeper.
    if in.extra.w < -0.5 {
        let depth = clamp(in.water / 300.0, 0.0, 1.0);
        let sea = mix(vec3<f32>(0.16, 0.38, 0.62), vec3<f32>(0.03, 0.10, 0.30), depth);
        color = sea * (0.75 + 0.35 * lambert);
    }

    // Rivers: fade in from about 3 km² of drainage area upward.
    let river = clamp((in.attrs.y - 0.5) / 2.0, 0.0, 1.0) * u.shading.y;
    color = mix(color, vec3<f32>(0.10, 0.28, 0.65), river);

    // The target is a plain 8-bit texture that egui treats as sRGB-encoded.
    return vec4<f32>(pow(color, vec3<f32>(1.0 / 2.2)), 1.0);
}
