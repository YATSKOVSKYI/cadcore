//! `import_step` on a file cadcore itself wrote: a fused two-layer lattice,
//! trimmed through the axes of its outer filaments, with two plates imprinted
//! on the cut faces (3 solids, 76 faces).
//!
//! The fixture is valid in OpenCASCADE and SolidWorks. The importer used to
//! drop 20 of its faces, leave ~600 open edges and miss the lattice volume:
//!
//! * a simple `B_SPLINE_CURVE_WITH_KNOTS('', 3, ...)` was read with its name
//!   as the degree, so every fitted intersection curve became a chord and
//!   every crossing window a two-point loop that was thrown away;
//! * ear clipping bit off collinear "ears" along straight rims and refinement
//!   folded the face over them;
//! * refinement probed a point beyond each side instead of its middle and
//!   spent the triangle budget along the rims;
//! * the repair passes welded the plates' contact edges to the lattice's
//!   (one edge, four faces) and turned whole faces inside out.
//!
//! Reference volumes are OpenCASCADE's (FreeCAD `Part.read(..).Volume`).

use std::collections::{BTreeMap, HashMap, HashSet};

use cadcore_mesh::{import_step, mesh_volume, FaceMesh, ImportOptions};

const STEP: &str = include_str!("fixtures/lattice_trimmed_plates.step");

/// OCC volume of each solid, in file order (lattice, plate, plate).
const OCC_VOLUME: [f64; 3] = [5.169166557445258, 1.2974627084947339, 1.2974627042878535];

/// Face ids per solid, from the file's own `CLOSED_SHELL` lines.
fn shells(step: &str) -> Vec<Vec<u32>> {
    step.split(';')
        .filter(|s| s.contains("CLOSED_SHELL"))
        .map(|stmt| {
            let list = &stmt[stmt.rfind('(').unwrap() + 1..stmt.find(')').unwrap()];
            list.split(',').map(|r| r.trim().trim_start_matches('#').parse().unwrap()).collect()
        })
        .collect()
}

fn volumes_by_solid(faces: &[FaceMesh]) -> Vec<f64> {
    let mut by: BTreeMap<u32, f64> = BTreeMap::new();
    for f in faces {
        *by.entry(f.solid_id).or_default() += mesh_volume(std::slice::from_ref(f));
    }
    by.into_values().collect()
}

/// Open and same-direction edges per solid, on exact vertex positions.
fn defects(faces: &[FaceMesh]) -> (usize, usize) {
    type K = [u32; 4];
    let mut dir: HashMap<(K, K), usize> = HashMap::new();
    for f in faces {
        let key = |i: u32| {
            let o = i as usize * 3;
            [f.solid_id, f.positions[o].to_bits(), f.positions[o + 1].to_bits(), f.positions[o + 2].to_bits()]
        };
        for t in f.indices.chunks_exact(3) {
            let v = [key(t[0]), key(t[1]), key(t[2])];
            if v[0] == v[1] || v[1] == v[2] || v[0] == v[2] {
                continue;
            }
            for e in 0..3 {
                *dir.entry((v[e], v[(e + 1) % 3])).or_default() += 1;
            }
        }
    }
    let open = dir.iter().filter(|((a, b), &n)| n + dir.get(&(*b, *a)).copied().unwrap_or(0) == 1).count();
    let same = dir.values().map(|&n| n.saturating_sub(1)).sum();
    (open, same)
}

fn import(tol: f64) -> (Vec<FaceMesh>, cadcore_mesh::ImportReport) {
    import_step(STEP, &ImportOptions { chord_tol: tol, ..Default::default() }).expect("import")
}

#[test]
fn every_face_of_an_own_lattice_with_plates_is_meshed_closed() {
    let (faces, r) = import(0.001);
    assert_eq!(r.solids, 3);
    assert_eq!(r.faces_total, 76);
    assert_eq!(r.faces_meshed, 76, "failures: {:?}", r.failures);
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    // Closed and consistently wound as triangulated, with nothing for the
    // repair passes to do.
    assert_eq!((r.open_edges, r.inconsistent_edges), (0, 0));
    assert_eq!((r.capped_holes, r.rewound_triangles, r.stray_loops), (0, 0, 0));
    assert_eq!(defects(&faces), (0, 0));

    let shells = shells(STEP);
    assert_eq!(shells.iter().map(|s| s.len()).collect::<Vec<_>>(), vec![56, 10, 10]);
    let drawn: HashSet<u32> = faces.iter().filter(|f| !f.indices.is_empty()).map(|f| f.face_id).collect();
    for (s, ids) in shells.iter().enumerate() {
        for id in ids {
            assert!(drawn.contains(id), "face #{id} of solid {s} has no triangles");
        }
    }

    let vols = volumes_by_solid(&faces);
    assert_eq!(vols.len(), 3);
    // The plates are flat: exact.
    for s in 1..3 {
        assert!((vols[s] / OCC_VOLUME[s] - 1.0).abs() < 1e-6, "plate {s}: {} vs {}", vols[s], OCC_VOLUME[s]);
    }
    // The lattice is curved: an inscribed mesh falls short of the solid by
    // about (4/3)·s/r for a mean chord sag s on tubes of radius r — at most
    // 0.48 % at a 1 µm tolerance on r = 0.275 mm. It must never come out
    // larger, which is what overlapping or folded faces did.
    let err = vols[0] / OCC_VOLUME[0] - 1.0;
    assert!(err < 0.0 && err > -0.0025, "lattice volume {} vs {} ({:+.3} %)", vols[0], OCC_VOLUME[0], err * 100.0);
}

#[test]
fn lattice_volume_converges_to_the_exact_solid() {
    // A tighter tolerance must bring the volume closer, and within 0.1 %.
    let coarse = volumes_by_solid(&import(0.001).0)[0];
    let (faces, r) = import(0.0003);
    assert_eq!(r.faces_meshed, 76, "failures: {:?}", r.failures);
    let fine = volumes_by_solid(&faces)[0];
    let (e_coarse, e_fine) = (coarse / OCC_VOLUME[0] - 1.0, fine / OCC_VOLUME[0] - 1.0);
    assert!(e_fine.abs() < e_coarse.abs(), "{e_coarse:+.5} -> {e_fine:+.5}");
    assert!(e_fine.abs() < 1e-3, "lattice volume {fine} vs {} ({:+.3} %)", OCC_VOLUME[0], e_fine * 100.0);
}
