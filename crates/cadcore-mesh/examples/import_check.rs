//! Mesh a STEP file with `import_step` and print the report and volume.
//!
//! `cargo run --release -p cadcore-mesh --example import_check -- file.step [chord_tol]`
use cadcore_mesh::{import_step, mesh_volume, ImportOptions};

fn main() {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: import_check <file.step> [chord_tol]");
    let tol: f64 = args.next().map(|s| s.parse().expect("chord_tol")).unwrap_or(0.001);
    let text = std::fs::read_to_string(&path).expect("read");
    let t = std::time::Instant::now();
    let (faces, r) = import_step(&text, &ImportOptions { chord_tol: tol, ..Default::default() }).expect("import");
    println!("{path}: {:.2} s", t.elapsed().as_secs_f64());
    println!(
        "solids {} faces {}/{} failed {} tris {} open {} inconsistent {} capped {} stray {} rewound {}",
        r.solids, r.faces_meshed, r.faces_total, r.faces_failed, r.triangles, r.open_edges,
        r.inconsistent_edges, r.capped_holes, r.stray_loops, r.rewound_triangles
    );
    for f in &r.failures { println!("  failure: {f}"); }
    for w in &r.warnings { println!("  warning: {w}"); }
    let empty: Vec<_> = faces.iter().filter(|f| f.indices.is_empty()).map(|f| f.face_id).collect();
    println!("empty face meshes: {empty:?}");
    println!("volume {:.6}", mesh_volume(&faces));
    // Per solid volume and per face edge defects on exact (f32 bit) keys.
    let mut vols: std::collections::BTreeMap<u32, f64> = Default::default();
    for f in &faces {
        *vols.entry(f.solid_id).or_default() += mesh_volume(std::slice::from_ref(f));
    }
    println!("volume per solid {vols:?}");
    type K = [u32; 4];
    let key = |f: &cadcore_mesh::FaceMesh, i: u32| -> K {
        let o = i as usize * 3;
        [f.solid_id, f.positions[o].to_bits(), f.positions[o + 1].to_bits(), f.positions[o + 2].to_bits()]
    };
    let mut dir: std::collections::HashMap<(K, K), Vec<u32>> = Default::default();
    for f in &faces {
        for t in f.indices.chunks_exact(3) {
            let v = [key(f, t[0]), key(f, t[1]), key(f, t[2])];
            if v[0] == v[1] || v[1] == v[2] || v[0] == v[2] { continue; }
            for e in 0..3 { dir.entry((v[e], v[(e + 1) % 3])).or_default().push(f.face_id); }
        }
    }
    let mut per: std::collections::BTreeMap<u32, [usize; 3]> = Default::default();
    for ((a, b), fs) in &dir {
        let back = dir.get(&(*b, *a)).map(|v| v.len()).unwrap_or(0);
        if fs.len() + back == 1 { per.entry(fs[0]).or_default()[0] += 1; }
        if fs.len() > 1 {
            for w in fs.windows(2) {
                if w[0] == w[1] { per.entry(w[0]).or_default()[1] += 1; } else {
                    if std::env::var("IMPORT_PERFACE").is_ok() {
                        let p = |k: &K| [f32::from_bits(k[1]), f32::from_bits(k[2]), f32::from_bits(k[3])];
                        println!("  cross same-dir #{} #{}: {:?} -> {:?}", w[0], w[1], p(a), p(b));
                    } per.entry(w[0]).or_default()[2] += 1; per.entry(w[1]).or_default()[2] += 1; }
            }
        }
    }
    let mut tot = [0usize; 3];
    for v in per.values() { for k in 0..3 { tot[k] += v[k]; } }
    println!("exact keys: open {} same-dir within face {} same-dir across faces {}", tot[0], tot[1], tot[2] / 2);
    if std::env::var("IMPORT_PERFACE").is_ok() {
        for (f, v) in &per { println!("  face #{f}: open {} inner-bad {} cross-bad {}", v[0], v[1], v[2]); }
    }
    if let Ok(out) = std::env::var("IMPORT_AREAS") {
        let mut txt = String::new();
        for f in &faces {
            let p = |i: u32| {
                let i = i as usize * 3;
                [f.positions[i] as f64, f.positions[i + 1] as f64, f.positions[i + 2] as f64]
            };
            let mut a = 0.0;
            for t in f.indices.chunks(3) {
                let (p0, p1, p2) = (p(t[0]), p(t[1]), p(t[2]));
                let u = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                let v = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                let c = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
                a += 0.5 * (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
            }
            let fv = mesh_volume(std::slice::from_ref(f));
            txt += &format!("{} {} {:.9} {} {:.9}
", f.solid_id, f.face_id, a, f.indices.len() / 3, fv);
        }
        std::fs::write(out, txt).expect("write areas");
    }
}

