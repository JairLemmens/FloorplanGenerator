// Joints at a reflex corner of the outline where an interior wall leaves nearly in line with the façade edge that ends
// there (fixtures/building: one storey, an L-shaped outline (0,0) V (3,-3) (7,-3) (7,4) (0,4), the interior wall from V
// to (7, V.y); façade layers inside the outline, interior wall layers on one side of its line). The façade's inner
// plate and the interior wall's plate face the same room but lie 0.3 m apart: nearly parallel, their lines meet metres
// from the corner, and joining them there stretched both plates out of the building.
use floorplan_backend::building::Building;
use floorplan_backend::topology::ops::TopologyOps;
use serde_json::Value;
use std::fs;

/// How far each wall layer runs past the ends of its wall, the worst per fixture: (metres, face, layer name).
fn worst_overrun(fixture: &str) -> (f64, String, String) {
    let topology = fs::read_to_string(format!("tests/fixtures/building/{fixture}")).unwrap();
    let construction = fs::read_to_string("tests/fixtures/building/construction.json").unwrap();
    let data: Value = serde_json::from_str(&topology).unwrap();
    let mut building = Building::from_json(&topology, &construction).unwrap();
    building.solve_joints(false);

    let mut worst = (0.0, String::new(), String::new());
    for id in building.topology.face_ids() {
        let face = serde_json::to_value(building.topology.face(id).unwrap()).unwrap();
        let uuid = face["uuid"].as_str().unwrap().to_string();
        let spec = &data["faces"][&uuid];
        if spec["type"] != "Facade" && spec["type"] != "Internal wall" {
            continue;
        }
        // the wall in plan: the face's corners at its lowest level
        let corners: Vec<[f64; 3]> = spec["verts"].as_array().unwrap().iter().map(|v| {
            let c = &data["verts"][v.as_str().unwrap()]["coords"];
            [c[0].as_f64().unwrap(), c[1].as_f64().unwrap(), c[2].as_f64().unwrap()]
        }).collect();
        let z0 = corners.iter().map(|c| c[2]).fold(f64::INFINITY, f64::min);
        let ends: Vec<&[f64; 3]> = corners.iter().filter(|c| c[2] == z0).collect();
        let (a, b) = (ends[0], ends[1]);
        let length = (b[0] - a[0]).hypot(b[1] - a[1]);
        let along = |p: &Value| {
            ((p["x"].as_f64().unwrap() - a[0]) * (b[0] - a[0]) + (p["y"].as_f64().unwrap() - a[1]) * (b[1] - a[1])) / length
        };
        for (name, _, _, surfaces, _) in building.layer_geometry(id).unwrap() {
            let surfaces = serde_json::to_value(surfaces).unwrap();
            for p in surfaces["inner"].as_array().unwrap().iter().chain(surfaces["outer"].as_array().unwrap()) {
                let overrun = (-along(p)).max(along(p) - length);
                if overrun > worst.0 {
                    worst = (overrun, uuid.clone(), name.clone());
                }
            }
        }
    }
    worst
}

// A layer may run past its wall into the corner, by no more than the walls meeting there are thick together (façade
// 0.32 m, interior wall 0.12 m).
const CORNER: f64 = 0.44;

#[test]
fn interior_wall_4_degrees_off_the_facade_stays_in_the_corner() {
    let (overrun, face, layer) = worst_overrun("reflex_corner_4deg.json");
    assert!(overrun <= CORNER, "{face} {layer} runs {overrun:.3} m past its wall");
}

#[test]
fn interior_wall_10_degrees_off_the_facade_stays_in_the_corner() {
    let (overrun, face, layer) = worst_overrun("reflex_corner_10deg.json");
    assert!(overrun <= CORNER, "{face} {layer} runs {overrun:.3} m past its wall");
}
