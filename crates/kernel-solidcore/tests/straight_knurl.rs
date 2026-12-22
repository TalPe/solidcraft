//! Existing-stock acceptance for the hybrid straight-groove operation.

use std::f64::consts::TAU;

use cad_geom::{det::DetMath, vec_geom::Vec3Geom};
use kernel::history::{BodyHistory, Change, EdgeOrigin, FaceOrigin};
use kernel::knurl::{Algorithm, Knurled, Request, SideOfGroove, straight};
use kernel::{Body, BoolOp, FaceSurface, PointClass, boolean, cylinder};
use solidcore_record::Vec3;
use solidcraft_kernel_solidcore as kernel;

type TestResult<T = ()> = std::result::Result<T, Box<dyn std::error::Error>>;

fn stock() -> kernel::Result<Body> {
    cylinder(Vec3::ZERO, Vec3::Z, 15.0, 28.0)
}

fn change(a: &Body, b: &Body, op: BoolOp) -> TestResult<Body> {
    Ok(boolean(a, b, op)?.ok_or("fixture Boolean was empty")?)
}

fn ask(radius: f64, n: u32) -> Request {
    Request { pitch: TAU * radius / f64::from(n), depth: 0.2, angle_deg: 90.0, offset: 4.0, length: 16.0, reverse: false }
}

fn wall(body: &Body, r: f64) -> TestResult<usize> {
    (0..body.face_count())
        .find(|&i| matches!(kernel::face_surface(body,i),Some(FaceSurface::Cylinder { radius,.. }) if (radius-r).abs()<1e-7))
        .ok_or_else(|| format!("fixture has no radius-{r} wall").into())
}

fn actual(body: &Body, radius: f64, request: Request, algorithm: Algorithm, count: u32) -> TestResult<Knurled> {
    let face = wall(body, radius)?;
    let result = straight(body, face, request)?;
    assert_eq!(result.algorithm, algorithm);
    assert_eq!(result.groove_count, count);
    assert_eq!(result.body.lumps()?.len(), 1);
    assert!(result.body.validity().is_empty());
    result.body.history().ok_or("missing stock history")?.check(&result.body, &[body])?;
    // Independent numerical integration of the radial area between the flank
    // (r sin(a) / sin(a-theta)) and the outer circle. No expected value comes
    // from the production planner or a measured body.
    let a = request.angle_deg.to_radians() / 2.0;
    let root = radius - request.depth;
    let mouth = a - (root / radius * a.det_sin()).det_asin();
    let dx = mouth / 4096.0;
    let area = (0..4096)
        .map(|i| {
            let flank = root * a.det_sin() / (a - (f64::from(i) + 0.5) * dx).det_sin();
            (radius * radius - flank * flank) * dx
        })
        .sum::<f64>();
    let expected = area * request.length * f64::from(count);
    let removed = body.volume_at(1e-8).ok_or("missing initial volume")? - result.body.volume_at(1e-8).ok_or("missing final volume")?;
    assert!((removed - expected).abs() < 1e-5, "removed {removed}, expected {expected}");
    for i in 0..count {
        for side in [SideOfGroove::FirstFlank, SideOfGroove::SecondFlank] {
            assert_eq!(result.groove_faces.iter().flatten().filter(|f| f.count == count && f.index == i && f.side == side).count(), 1);
        }
    }
    Ok(result)
}

fn preserved(before: &Body, after: &Body, radius: f64) -> TestResult {
    let original = wall(before, radius)?;
    preserved_face(before, after, original)
}

fn preserved_face(before: &Body, after: &Body, original: usize) -> TestResult {
    let expected = before.face_area(original)?.ok_or("original area")?;
    let history = after.history().ok_or("no exact history")?;
    let kept: Vec<_> = history
        .faces
        .iter()
        .enumerate()
        .filter(|(_, p)| p.change == Change::Kept && p.origins == [FaceOrigin::Face { operand: 0, face: original }])
        .collect();
    let [(id, _)] = kept.as_slice() else { return Err(format!("stock face {original} lost its unique kept lineage").into()) };
    let area = after.face_area(*id)?.ok_or("result area")?;
    assert!((area - expected).abs() < 1e-5);
    for original_edge in kernel::face_edge_indices(before, original) {
        let count = history
            .edges
            .iter()
            .filter(|e| e.faces.contains(id) && e.origins.contains(&EdgeOrigin::Edge { operand: 0, edge: original_edge }))
            .count();
        assert_eq!(count, 1, "stock edge {original_edge} lost its unique lineage on face {original}");
    }
    Ok(())
}

#[test]
fn a_cancelled_knurl_leaves_the_stock_unchanged() -> TestResult {
    struct Cancelled;
    impl kernel::watch::Watch for Cancelled {
        fn cancelled(&self) -> bool {
            true
        }
        fn progress(&self, _: &'static str, _: usize, _: usize) {}
    }

    let stock = stock()?;
    let face = wall(&stock, 15.0)?;
    let original = serde_json::to_vec(stock.record())?;
    let error =
        kernel::watch::watching(std::sync::Arc::new(Cancelled), || straight(&stock, face, ask(15.0, 20))).err().ok_or("expected cancellation")?;
    assert!(error.to_string().contains("knurl cancelled"), "{error}");
    use solidcraft_kernel_api::{KnurlGeometry, KnurlRequest, Modelling};
    for geometry in [
        KnurlGeometry::Diagonal { left: true, angle_deg: 30.0 },
        KnurlGeometry::Diamond { recessed: false, angle_deg: 30.0 },
        KnurlGeometry::Cross { recessed: true },
    ] {
        let request = KnurlRequest { geometry, pitch: 8.0, depth: 0.3, angle_deg: 90.0, offset: 3.0, length: Some(20.0), reverse: false };
        let refused = kernel::watch::watching(std::sync::Arc::new(Cancelled), || kernel::Solidcore.knurl(&stock, face, request))
            .err().ok_or("expected cancellation for the advanced pattern")?;
        assert!(refused.to_string().contains("knurl cancelled"), "{refused}");
    }
    assert_eq!(serde_json::to_vec(stock.record())?, original);
    Ok(())
}

#[test]
fn complete_cylinders_are_built_directly_and_tubes_keep_their_bore() -> TestResult {
    let stock = stock()?;
    actual(&stock, 15.0, ask(15.0, 20), Algorithm::Direct, 20)?;
    let reference = actual(&stock, 15.0, Request { length: 20.0, pitch: 1.0, depth: 0.3, ..ask(15.0, 94) }, Algorithm::Direct, 94)?;
    assert!((reference.effective_pitch - 1.0026359532733382).abs() < 1e-12);
    actual(&stock, 15.0, Request { offset: 0.0, length: 28.0, pitch: 1.0, depth: 0.3, ..ask(15.0, 94) }, Algorithm::Direct, 94)?;
    let bore = cylinder(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, 12.0, 30.0)?;
    let tube = change(&stock, &bore, BoolOp::Cut)?;
    let result = actual(&tube, 15.0, ask(15.0, 20), Algorithm::CompoundCut, 20)?;
    preserved(&tube, &result.body, 12.0)?;
    let full = actual(&tube, 15.0, Request { offset: 0.0, length: 28.0, ..ask(15.0, 20) }, Algorithm::CompoundCut, 20)?;
    preserved(&tube, &full.body, 12.0)?;
    let [a, b] = [body_class(&result.body, Vec3::new(11.9, 0.0, 10.0))?, body_class(&result.body, Vec3::new(12.1, 0.0, 10.0))?];
    assert_eq!([a, b], [PointClass::Outside, PointClass::Inside]);
    assert!(straight(&tube, wall(&tube, 15.0)?, Request { depth: 3.1, ..ask(15.0, 20) }).is_err());
    let thin_bore = cylinder(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, 14.9, 30.0)?;
    let thin = change(&stock, &thin_bore, BoolOp::Cut)?;
    let error = straight(&thin, wall(&thin, 15.0)?, ask(15.0, 20)).err().ok_or("expected a wall clearance refusal")?;
    assert!(error.to_string().contains("wall"), "{error}");
    let moved = kernel::transform(&tube, Vec3::new(23.0, -11.0, 71.0), Vec3::ZERO, Vec3::new(1.0, 2.0, 0.0), 0.6)?;
    let moved_result = actual(&moved, 15.0, Request { reverse: true, ..ask(15.0, 20) }, Algorithm::CompoundCut, 20)?;
    preserved(&moved, &moved_result.body, 12.0)?;
    let cylinder = kernel::transform(&stock, Vec3::new(23.0, -11.0, 71.0), Vec3::ZERO, Vec3::new(1.0, 2.0, 0.0), 0.6)?;
    actual(&cylinder, 15.0, Request { reverse: true, ..ask(15.0, 20) }, Algorithm::Direct, 20)?;
    Ok(())
}

fn body_class(body: &Body, at: Vec3) -> TestResult<PointClass> {
    Ok(body.classify_point(at)?)
}

fn stepped() -> TestResult<Body> {
    let shoulder = cylinder(Vec3::new(0.0, 0.0, -6.0), Vec3::Z, 20.0, 6.0)?;
    change(&stock()?, &shoulder, BoolOp::Union)
}

#[test]
fn shoulders_ends_and_other_diameters_keep_stock_lineage() -> TestResult {
    let shaft = stepped()?;
    let result = actual(&shaft, 15.0, ask(15.0, 20), Algorithm::CompoundCut, 20)?;
    preserved(&shaft, &result.body, 20.0)?;
    let other = actual(&shaft, 20.0, Request { offset: 1.0, length: 3.0, ..ask(20.0, 20) }, Algorithm::CompoundCut, 20)?;
    preserved(&shaft, &other.body, 15.0)?;
    for body in [kernel::chamfer(&stock()?, &[Vec3::new(15.0, 0.0, 28.0)], 1.0)?, kernel::fillet(&stock()?, &[Vec3::new(15.0, 0.0, 28.0)], 1.0)?] {
        let pick = wall(&body, 15.0)?;
        let result = actual(&body, 15.0, ask(15.0, 20), Algorithm::CompoundCut, 20)?;
        for face in (0..body.face_count()).filter(|&face| face != pick) {
            preserved_face(&body, &result.body, face)?;
        }
    }
    let moved = kernel::transform(&shaft, Vec3::new(23.0, -11.0, 71.0), Vec3::ZERO, Vec3::new(1.0, 2.0, 0.0), 0.6)?;
    let result = actual(&moved, 15.0, ask(15.0, 20), Algorithm::CompoundCut, 20)?;
    preserved(&moved, &result.body, 20.0)?;
    Ok(())
}

#[test]
fn remote_holes_are_preserved_and_intersecting_holes_are_refused() -> TestResult {
    let stock = stock()?;
    let drill = cylinder(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, 3.0, 10.0)?;
    let bored = change(&stock, &drill, BoolOp::Cut)?;
    let result = actual(&bored, 15.0, ask(15.0, 20), Algorithm::CompoundCut, 20)?;
    preserved(&bored, &result.body, 3.0)?;
    // The floor at z=9 intersects the band axially. Its exact disk lies
    // within radius 12, even though the projection box reaches past 14.8.
    let drill = cylinder(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, 12.0, 10.0)?;
    let bored = change(&stock, &drill, BoolOp::Cut)?;
    let floor = (0..bored.face_count())
        .find(|&face| bored.planar_face(face).is_some_and(|plane| (plane.origin.z - 9.0).abs() < 1e-7))
        .ok_or("fixture has no blind bore floor")?;
    let result = actual(&bored, 15.0, ask(15.0, 20), Algorithm::CompoundCut, 20)?;
    preserved(&bored, &result.body, 12.0)?;
    preserved_face(&bored, &result.body, floor)?;

    // A blind bore that reaches into the cutter's radial range remains unsafe.
    let drill = cylinder(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, 14.9, 10.0)?;
    let thin = change(&stock, &drill, BoolOp::Cut)?;
    let original = serde_json::to_vec(thin.record())?;
    let refusal = straight(&thin, wall(&thin, 15.0)?, ask(15.0, 20)).err().ok_or("expected a wall-clearance refusal")?;
    assert!(refusal.to_string().contains("wall clearance"), "{refusal}");
    assert_eq!(serde_json::to_vec(thin.record())?, original);

    let radial = |z| cylinder(Vec3::new(12.0, 0.0, z), Vec3::X, 1.0, 8.0);
    let remote = change(&stock, &radial(2.0)?, BoolOp::Cut)?;
    let result = actual(&remote, 15.0, ask(15.0, 20), Algorithm::CompoundCut, 20)?;
    preserved(&remote, &result.body, 1.0)?;
    let crossing = change(&stock, &radial(12.0)?, BoolOp::Cut)?;
    let saved = serde_json::to_vec(crossing.record())?;
    let refusal = straight(&crossing, wall(&crossing, 15.0)?, ask(15.0, 20)).err().ok_or("expected a band refusal")?;
    assert!(refusal.to_string().contains("enters the requested band"), "{refusal}");
    assert_eq!(serde_json::to_vec(crossing.record())?, saved);
    Ok(())
}

#[test]
fn deterministic_rebuilds_change_count_and_route_explicitly() -> TestResult {
    let plain = stock()?;
    let advanced = stepped()?;
    let a = actual(&plain, 15.0, ask(15.0, 20), Algorithm::Direct, 20)?;
    let b = actual(&plain, 15.0, ask(15.0, 20), Algorithm::Direct, 20)?;
    assert_eq!(a.groove_faces, b.groove_faces);
    assert_eq!(a.body.history(), b.body.history());
    assert_eq!(a.body.record(), b.body.record());
    let c = actual(&plain, 15.0, ask(15.0, 21), Algorithm::Direct, 21)?;
    assert!(!c.groove_faces.iter().flatten().any(|f| a.groove_faces.contains(&Some(*f))));
    let d = actual(&advanced, 15.0, ask(15.0, 20), Algorithm::CompoundCut, 20)?;
    let rerun = actual(&advanced, 15.0, ask(15.0, 20), Algorithm::CompoundCut, 20)?;
    assert_eq!(d.groove_faces, rerun.groove_faces);
    assert_eq!(d.body.history(), rerun.body.history());
    assert_eq!(d.body.record(), rerun.body.record());
    for role in a.groove_faces.iter().flatten() {
        assert!(d.groove_faces.contains(&Some(*role)));
    }
    actual(&plain, 15.0, Request { angle_deg: 70.0, ..ask(15.0, 20) }, Algorithm::Direct, 20)?;
    let end_band = actual(&plain, 15.0, Request { offset: 0.0, ..ask(15.0, 20) }, Algorithm::CompoundCut, 20)?;
    for role in end_band.groove_faces.iter().flatten() {
        assert!(a.groove_faces.contains(&Some(*role)));
    }
    for (body, n) in [(&plain, 501), (&advanced, 101)] {
        assert!(straight(body, wall(body, 15.0)?, ask(15.0, n)).err().is_some_and(|e| e.to_string().contains("pitch must give")));
    }
    for request in [
        Request { pitch: f64::NAN, ..ask(15.0, 20) },
        Request { offset: -1.0, ..ask(15.0, 20) },
        Request { length: 30.0, ..ask(15.0, 20) },
        Request { depth: 15.0, ..ask(15.0, 20) },
    ] {
        assert!(straight(&plain, wall(&plain, 15.0)?, request).is_err());
    }
    assert!(straight(&plain, usize::MAX, ask(15.0, 20)).is_err());
    Ok(())
}

#[test]
fn axial_route_changes_keep_logical_groove_flanks_and_the_far_cap() -> TestResult {
    let body = stock()?;
    let request = ask(15.0, 20);
    let interior = actual(&body, 15.0, request, Algorithm::Direct, 20)?;
    let one_end = actual(&body, 15.0, Request { offset: 0.0, ..request }, Algorithm::CompoundCut, 20)?;
    let full = actual(&body, 15.0, Request { offset: 0.0, length: 28.0, ..request }, Algorithm::Direct, 20)?;
    let far_cap = body.face_at_point(Vec3::new(0.0, 0.0, 28.0))?.ok_or("far cap missing")?;
    let stock_rims = kernel::face_edge_indices(&body, far_cap);
    let cap_area = std::f64::consts::PI * 15.0 * 15.0;
    let mut rim_edge_counts = Vec::new();
    for rebuilt in [&interior.body, &one_end.body] {
        let cap = rebuilt.face_at_point(Vec3::new(0.0, 0.0, 28.0))?.ok_or("rebuilt far cap missing")?;
        let history = rebuilt.history().ok_or("missing stock history")?;
        assert_eq!(history.faces[cap].origins, [FaceOrigin::Face { operand: 0, face: far_cap }]);
        assert!((rebuilt.face_area(cap)?.ok_or("missing cap area")? - cap_area).abs() < 1e-8);
        let rims = kernel::face_edge_indices(rebuilt, cap);
        let mut span = 0.0;
        for &edge in &rims {
            assert!(stock_rims.iter().any(|&index| history.edges[edge].origins.contains(&EdgeOrigin::Edge { operand: 0, edge: index })));
            let circle = kernel::edge_circle(rebuilt, edge).ok_or("expected a circular rim descendant")?;
            assert!((circle.radius - 15.0).abs() < 1e-8);
            assert!(circle.center.x.abs() < 1e-8 && circle.center.y.abs() < 1e-8 && (circle.center.z - 28.0).abs() < 1e-8);
            span += circle.angle.abs();
        }
        assert!((span - TAU).abs() < 1e-8);
        rim_edge_counts.push(rims.len());
    }
    assert_eq!(rim_edge_counts[0], 1, "periodic interior skin must keep the complete original rim");
    assert_eq!(interior.groove_faces.iter().flatten().count(), 80);
    assert_eq!(one_end.groove_faces.iter().flatten().count(), 60);
    assert_eq!(full.groove_faces.iter().flatten().count(), 40);
    for flank in full.groove_faces.iter().flatten() {
        assert!(interior.groove_faces.contains(&Some(*flank)));
        assert!(one_end.groove_faces.contains(&Some(*flank)));
    }

    let dense = Request { depth: 0.1, ..ask(15.0, 101) };
    let refusal = straight(&body, wall(&body, 15.0)?, Request { offset: 0.0, ..dense }).err().ok_or("the compound limit must refuse 101 grooves")?;
    assert!(refusal.to_string().contains("between 2 and 100 grooves"), "{refusal}");
    Ok(())
}

#[test]
fn intact_and_consumed_rims_have_distinct_coverage_of_their_exact_source_edge() -> TestResult {
    // The source rim moves and the groove count changes in the second fixture.
    // Find it on the rebuilt stock itself, with a different, equally round rim
    // on the other end of the cylinder.
    for (radius, height, pitch, count, base, axis) in
        [(15.0, 28.0, 4.7, 20, Vec3::ZERO, Vec3::Z), (16.0, 30.0, 4.0, 25, Vec3::new(50.0, 10.0, -20.0), Vec3::X)]
    {
        let body = cylinder(base, axis, radius, height)?;
        let top = base + axis * height;
        let cap = body.face_at_point(top)?.ok_or("stock top cap missing")?;
        let opposite = body.face_at_point(base)?.ok_or("stock bottom cap missing")?;
        let rim_edges = kernel::face_edge_indices(&body, cap);
        let [rim] = rim_edges.as_slice() else { return Err("stock has no single top rim".into()) };
        let rim = *rim;
        let opposite_rims = kernel::face_edge_indices(&body, opposite);
        let source = EdgeOrigin::Edge { operand: 0, edge: rim };
        let request = Request { pitch, ..ask(radius, count) };
        let untouched = actual(&body, radius, request, Algorithm::Direct, count)?;
        let consumed = actual(&body, radius, Request { offset: 0.0, length: height, ..request }, Algorithm::Direct, count)?;
        let half_mouth_angle = std::f64::consts::FRAC_PI_4 - ((radius - request.depth) * std::f64::consts::FRAC_1_SQRT_2 / radius).det_asin();
        let remaining_span = TAU - 2.0 * f64::from(count) * half_mouth_angle;
        for (result, expected_span, expected_cap_change) in [(&untouched.body, TAU, Change::Kept), (&consumed.body, remaining_span, Change::Modified)]
        {
            let cap_index = result.face_at_point(top)?.ok_or("knurled top cap missing")?;
            let history = result.history().ok_or("missing rim history")?;
            assert_eq!(history.faces[cap_index].origins, [FaceOrigin::Face { operand: 0, face: cap }]);
            assert_eq!(history.faces[cap_index].change, expected_cap_change);
            let topology = result.topology();
            let mut degrees = std::collections::BTreeMap::<u32, usize>::new();
            let mut pairs = Vec::new();
            let mut span = 0.0;
            for edge in kernel::face_edge_indices(result, cap_index) {
                let origins = &history.edges[edge].origins;
                assert!(opposite_rims.iter().all(|&other| !origins.contains(&EdgeOrigin::Edge { operand: 0, edge: other })));
                if origins.contains(&source) {
                    let circle = kernel::edge_circle(result, edge).ok_or("noncircular rim descendant")?;
                    let centre = circle.center - top;
                    assert!(centre.x.det_hypot(centre.y).det_hypot(centre.z) < 1e-8);
                    assert!((circle.radius - radius).abs() < 1e-8);
                    span += circle.angle.abs();
                    let vertices = topology.edge_vertices(edge).ok_or("rim edge vertices missing")?;
                    pairs.push(vertices);
                    for vertex in vertices {
                        *degrees.entry(vertex).or_default() += 1;
                    }
                }
            }
            assert!((span - expected_span).abs() < 1e-8, "{span} vs {expected_span}");
            if expected_cap_change == Change::Kept {
                assert_eq!(pairs.len(), 1, "a new seam must not split the stock circle");
                assert!(degrees.values().all(|&degree| degree == 2));
                let [start, mut end] = pairs.pop().ok_or("empty rim")?;
                while !pairs.is_empty() {
                    let next = pairs.iter().position(|pair| pair.contains(&end)).ok_or("disconnected rim arcs")?;
                    let [a, b] = pairs.swap_remove(next);
                    end = if a == end { b } else { a };
                }
                assert_eq!(end, start);
            } else {
                assert_eq!(degrees.values().filter(|&&degree| degree == 1).count(), 2 * count as usize);
            }
        }
    }
    Ok(())
}

/// Opt-in STEP and optimized timing sample. Automated geometry tests above
/// carry the assertions, so workstation load never decides a test result.
#[test]
fn export_and_measure_when_requested() -> TestResult {
    let Some(dir) = std::env::var_os("KNURL_PHASE3_ARTIFACTS") else { return Ok(()) };
    let dir = std::path::PathBuf::from(dir);
    std::fs::create_dir_all(&dir)?;
    let tube = change(&stock()?, &cylinder(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, 12.0, 30.0)?, BoolOp::Cut)?;
    for (name, body, n, algorithm) in [
        ("direct-100", stock()?, 100, Algorithm::Direct),
        ("direct-500", stock()?, 500, Algorithm::Direct),
        ("compound-100", stepped()?, 100, Algorithm::CompoundCut),
        ("compound-tube-20", tube, 20, Algorithm::CompoundCut),
    ] {
        let face = wall(&body, 15.0)?;
        let request = Request { depth: TAU * 15.0 / f64::from(n) * 0.25, ..ask(15.0, n) };
        let mut times = Vec::new();
        let mut last = None;
        for _ in 0..3 {
            let t = std::time::Instant::now();
            let result = straight(&body, face, request)?;
            times.push(t.elapsed().as_secs_f64());
            assert_eq!(result.algorithm, algorithm);
            last = Some(result.body);
        }
        times.sort_by(f64::total_cmp);
        let body = last.ok_or("no measured result")?;
        let step = kernel::step_export(&[&body], "SolidCraft")?;
        let path = dir.join(format!("{name}.step"));
        std::fs::write(&path, step)?;
        let read = kernel::step_import(&std::fs::read_to_string(&path)?)?;
        let [reopened] = read.bodies.as_slice() else { return Err("STEP lost its single solid".into()) };
        assert!(reopened.closed && kernel::validity(&reopened.body).ok());
        let before = body.volume_at(1e-8).ok_or("no original volume")?;
        let after = reopened.body.volume_at(1e-8).ok_or("no STEP volume")?;
        assert!((after - before).abs() < before * 1e-7);
        println!("{name} {times:?} seconds, {} faces, STEP volume {after:.9}", body.face_count());
    }
    Ok(())
}

fn diagonal_request(left: bool, count: u32, degrees: f64, offset: f64, length: Option<f64>) -> solidcraft_kernel_api::KnurlRequest {
    use solidcraft_kernel_api::{KnurlGeometry, KnurlRequest};
    KnurlRequest {
        geometry: KnurlGeometry::Diagonal { left, angle_deg: degrees },
        pitch: TAU * 15.0 * degrees.to_radians().det_cos() / f64::from(count),
        depth: 0.3,
        angle_deg: 90.0,
        offset,
        length,
        reverse: false,
    }
}

#[test]
fn diagonal_interior_grooves_keep_complete_rims_and_match_analytic_volume() -> TestResult {
    use solidcraft_kernel_api::Modelling;
    let stock = stock()?;
    let face = wall(&stock, 15.0)?;
    for (count, degrees, removed) in [(6, 30.0, 12.301771843), (67, 45.0, 166.712601345), (82, 30.0, 168.124215194), (100, 30.0, 205.029530725)] {
        for left in [false, true] {
            let result = kernel::Solidcore.knurl(&stock, face, diagonal_request(left, count, degrees, 3.0, Some(20.0)))?;
            assert_eq!(result.groove_count, count);
            assert_eq!(result.body.lumps()?.len(), 1);
            let change = stock.volume_at(1e-7).ok_or("stock volume")? - result.body.volume_at(1e-7).ok_or("knurl volume")?;
            assert!((change - removed).abs() < 1e-6);
            preserved_face(&stock, &result.body, (0..stock.face_count()).find(|&i| i != face).ok_or("stock cap")?)?;
            let history = result.body.history().ok_or("native diagonal ancestry")?;
            history.check(&result.body, &[&stock])?;
            let native = kernel::decode_native_body(&kernel::encode_native_body(&result.body)?)?;
            assert_eq!(native.record(), result.body.record());
            assert_eq!(native.history(), result.body.history());
        }
    }
    Ok(())
}

#[test]
fn diagonal_cap_bands_and_rigid_stock() -> TestResult {
    use solidcraft_kernel_api::Modelling;
    let original = stock()?;
    let stock = kernel::transform(&original, Vec3::new(7., -4., 11.), Vec3::ZERO, Vec3::X, 0.37)?;
    let face = wall(&stock, 15.0)?;
    for (offset, length) in [(0.0, None), (0.0, Some(20.0)), (8.0, Some(20.0)), (3.0, Some(20.0))] {
        for left in [false, true] {
            let result = kernel::Solidcore.knurl(&stock, face, diagonal_request(left, 6, 30.0, offset, length))?;
            assert_eq!(result.groove_count, 6);
            assert!(result.body.validity().is_empty());
            assert_eq!(result.body.lumps()?.len(), 1);
            let restored = kernel::step_import(&kernel::step_export(&[&result.body], "Diagonal band")?)?;
            assert_eq!(restored.bodies.len(), 1);
            let imported = &restored.bodies[0].body;
            assert!(imported.validity().is_empty());
        }
    }
    Ok(())
}

#[test]
fn diagonal_large_stock_full_and_partial_bands_are_qualified_through_500_starts() -> TestResult {
    use solidcraft_kernel_api::Modelling;
    let radius = 30.0;
    let height = 28.0;
    let body = kernel::cylinder(Vec3::ZERO, Vec3::Z, radius, height)?;
    let face = wall(&body, radius)?;
    for (count, pitch, depth, length) in [
        (163, 1.0, 0.3, None),
        (500, TAU * radius * (std::f64::consts::PI / 6.0).det_cos() / 500.0, 0.09, Some(20.0)),
    ] {
        for left in [true, false] {
            let request = solidcraft_kernel_api::KnurlRequest {
                pitch, depth, offset: if length.is_some() { 3.0 } else { 0.0 },
                ..diagonal_request(left, count, 30.0, 0.0, length)
            };
            let result = kernel::Solidcore.knurl(&body, face, request)?;
            assert_eq!(result.groove_count, count);
            assert!((result.root_diameter - 2.0 * (radius - depth)).abs() < 1e-8);
            assert!(result.body.validity().is_empty());
            assert_eq!(result.body.lumps()?.len(), 1);
            if count == 163 {
                // Independently integrate the transverse wedge by midpoint quadrature.
                // At the root the normal section scales the transverse slope by the
                // root-to-crest radius ratio and the helix's axial slope.
                let root = radius - depth;
                let transverse = (1.0_f64 + (root / radius * (std::f64::consts::PI / 6.0).det_tan()).powi(2)).sqrt().det_atan();
                let half_mouth = transverse - (root / radius * transverse.det_sin()).det_asin();
                let steps = 16_384;
                let increment = half_mouth / f64::from(steps);
                let area = (0..steps).map(|i| {
                    let theta = (f64::from(i) + 0.5) * increment;
                    let surface = root * transverse.det_sin() / (transverse - theta).det_sin();
                    (radius * radius - surface * surface) * increment
                }).sum::<f64>();
                let expected_removed = area * f64::from(count) * height;
                let stock_volume = std::f64::consts::PI * radius * radius * height;
                let volume = result.body.volume_at(1e-8).ok_or("missing modeled volume")?;
                assert!((stock_volume - volume - expected_removed).abs() < 1e-6);
                let step = kernel::step_export(&[&result.body], "163 diagonal grooves")?;
                let imported = kernel::step_import(&step)?;
                let [imported] = imported.bodies.as_slice() else { return Err("STEP lost the diagonal body".into()); };
                assert!(imported.closed && kernel::validity(&imported.body).ok());
            }
        }
    }
    Ok(())
}

#[test]
fn diagonal_material_follows_the_signed_helix_and_the_requested_root() -> TestResult {
    use solidcore_record::brep::Surface;
    use solidcraft_kernel_api::Modelling;
    let body = stock()?;
    let face = wall(&body, 15.0)?;
    let Surface::Cylinder { frame, .. } = &body.record().faces[face].surface else {
        return Err("missing analytical stock frame".into());
    };
    let origin = Vec3::from(frame.origin);
    let x = Vec3::from(frame.x_axis);
    let y = Vec3::from(frame.y_axis);
    let axis = x.cross(y);
    let point = |r, z, angle: f64| origin + axis * z + (x * angle.det_cos() + y * angle.det_sin()) * r;
    for left in [false, true] {
        let count = 12;
        let band = diagonal_request(left, count, 30.0, 3.0, Some(20.0));
        let knurled = kernel::Solidcore.knurl(&body, face, band)?.body;
        let sign = if left { -1.0 } else { 1.0 };
        let advance = sign * (std::f64::consts::PI / 6.0).det_tan() / 15.0;
        for z in [4.0, 11.0, 22.0] {
            for groove in 0..count {
                let theta = f64::from(groove) * TAU / f64::from(count) + advance * (z - 3.0);
                assert_eq!(body_class(&knurled, point(14.71, z, theta))?, PointClass::Outside);
                assert_eq!(body_class(&knurled, point(14.69, z, theta))?, PointClass::Inside);
                let land = theta + 0.5 * TAU / f64::from(count);
                assert_eq!(body_class(&knurled, point(14.99, z, land))?, PointClass::Inside);
            }
        }
    }
    Ok(())
}

#[test]
fn diagonal_keeps_both_stock_rims_available_for_blends() -> TestResult {
    use solidcraft_kernel_api::Modelling;
    let stock = stock()?;
    let wall = wall(&stock, 15.0)?;
    for left in [false, true] {
        let result = kernel::Solidcore.knurl(&stock, wall, diagonal_request(left, 12, 30.0, 3.0, Some(20.0)))?;
        for cap in (0..stock.face_count()).filter(|&face| face != wall) {
            preserved_face(&stock, &result.body, cap)?;
        }
        let picks = [Vec3::new(15.0, 0.0, 0.0), Vec3::new(0.0, 15.0, 28.0)];
        for pick in picks {
            let bevel = kernel::chamfer(&result.body, &[pick], 0.4)?;
            let round = kernel::fillet(&result.body, &[pick], 0.4)?;
            assert!(kernel::validity(&bevel).ok());
            assert!(kernel::validity(&round).ok());
        }
    }
    Ok(())
}

#[test]
fn crossing_knurl_removal_matches_raised_and_recessed_plans() -> TestResult {
    use cad_geom::knurl::{Input, Pattern, Plan};
    use solidcraft_kernel_api::{KnurlGeometry, KnurlRequest, Modelling};
    let stock = stock()?;
    let face = wall(&stock, 15.0)?;
    for (pattern, geometry, helix_angle) in [
        (Pattern::CrossRaised, KnurlGeometry::Cross { recessed: false }, None),
        (Pattern::CrossRecessed, KnurlGeometry::Cross { recessed: true }, None),
        (Pattern::DiamondRaised, KnurlGeometry::Diamond { recessed: false, angle_deg: 30.0 }, Some(30.0_f64.to_radians())),
        (Pattern::DiamondRecessed, KnurlGeometry::Diamond { recessed: true, angle_deg: 30.0 }, Some(30.0_f64.to_radians())),
    ] {
        let plan = Plan::new(Input {
            pattern,
            radius: 15.0,
            height: 28.0,
            pitch: 8.0,
            depth: 0.3,
            angle: std::f64::consts::FRAC_PI_2,
            helix_angle,
            offset: 3.0,
            length: 20.0,
            phase: 0.0,
            protected_radius: 0.0,
            tolerance: 2e-5,
            max_grooves: 24,
            max_intersections: 400,
        })?;
        let result = kernel::Solidcore.knurl(
            &stock,
            face,
            KnurlRequest { geometry, pitch: 8.0, depth: 0.3, angle_deg: 90.0, offset: 3.0, length: Some(20.0), reverse: false },
        )?;
        assert_eq!(result.body.lumps()?.len(), 1);
        assert!(result.body.validity().is_empty());
        assert_eq!(result.groove_count, plan.families()[0].ok_or("missing primary family")?.count());
        let volume = crossing_reference_volume(pattern);
        let actual = stock.volume_at(1e-7).ok_or("stock volume")? - result.body.volume_at(1e-7).ok_or("knurled volume")?;
        assert!((actual - volume).abs() < 0.002, "{pattern:?} removed {actual}, independent quadrature {volume}");
        for cap in (0..stock.face_count()).filter(|&index| index != face) {
            preserved_face(&stock, &result.body, cap)?;
        }
        let restored = kernel::step_import(&kernel::step_export(&[&result.body], "Intersecting Knurl")?)?;
        let [restored] = restored.bodies.as_slice() else { return Err("STEP lost its single solid".into()) };
        assert!(restored.closed && kernel::validity(&restored.body).ok());
        let step_volume = restored.body.volume_at(1e-7).ok_or("STEP volume")?;
        assert!((step_volume - result.body.volume_at(1e-7).ok_or("knurl volume")?).abs() < 0.002);
    }
    Ok(())
}

#[test]
fn advanced_knurl_rebuild_preserves_rims_and_retires_changed_groove_roles() -> TestResult {
    use solidcraft_kernel_api::{KnurlGeometry, KnurlRequest, Modelling};
    let cases = [
        KnurlGeometry::Diagonal { left: true, angle_deg: 30.0 },
        KnurlGeometry::Diagonal { left: false, angle_deg: 30.0 },
        KnurlGeometry::Diamond { recessed: false, angle_deg: 30.0 },
        KnurlGeometry::Diamond { recessed: true, angle_deg: 30.0 },
        KnurlGeometry::Cross { recessed: false },
        KnurlGeometry::Cross { recessed: true },
    ];
    let inputs = [stock()?, cylinder(Vec3::ZERO, Vec3::Z, 17.0, 28.0)?];
    for geometry in cases {
        let build = |stock: &Body, radius| -> TestResult<Vec<usize>> {
            let face = wall(stock, radius)?;
            let ask = KnurlRequest { geometry, pitch: 8.0, depth: 0.3, angle_deg: 90.0, offset: 3.0, length: Some(20.0), reverse: false };
            let result = kernel::Solidcore.knurl(stock, face, ask)?;
            assert!((result.root_diameter - (2.0 * radius - 0.6)).abs() < 1e-10);
            for cap in (0..stock.face_count()).filter(|&index| index != face) {
                preserved_face(stock, &result.body, cap)?;
            }
            let history = result.body.history().ok_or("missing rebuild history")?;
            history.check(&result.body, &[stock])?;
            let roles = history
                .faces
                .iter()
                .flat_map(|face| &face.origins)
                .filter_map(|origin| match origin {
                    FaceOrigin::Profile { segment } => Some(*segment),
                    _ => None,
                })
                .collect();
            Ok(roles)
        };
        let before = build(&inputs[0], 15.0)?;
        let after = build(&inputs[1], 17.0)?;
        assert!(!before.is_empty() && !after.is_empty(), "{geometry:?}");
        assert!(before.iter().all(|role| !after.contains(role)), "retargeted groove role in {geometry:?}");
    }
    Ok(())
}

// Integrate the area removed on successive coaxial cylindrical shells.
// Every width comes from the flank rays. The intersection is an exact product
// for rings and an integrated periodic interval overlap for opposite helices.
fn crossing_reference_volume(pattern: cad_geom::knurl::Pattern) -> f64 {
    use cad_geom::knurl::Pattern;
    let radius = 15.0;
    let root = 14.7;
    let length = 20.0;
    let circumference = TAU * radius;
    let diamond = matches!(pattern, Pattern::DiamondRaised | Pattern::DiamondRecessed);
    let recessed = matches!(pattern, Pattern::DiamondRecessed | Pattern::CrossRecessed);
    let beta = if diamond { std::f64::consts::PI / 6.0 } else { 0.0 };
    let advance = 2.0 * beta.det_tan();
    let starts = (circumference * beta.det_cos() / 8.0).round();
    let period = circumference / starts;
    let half = (1.0_f64.det_hypot(root / radius * beta.det_tan())).det_atan();
    let depth_step = (radius - root) / 16_384.0;
    (0..16_384)
        .map(|i| {
            let r = root + (f64::from(i) + 0.5) * depth_step;
            let width = 2.0 * radius * (half - (root / r * half.det_sin()).det_asin());
            let angular_area = starts * width * length;
            let (combined, overlap) = if diamond {
                let drift = length * advance;
                let cycles = (drift / period).floor();
                let rest = drift - cycles * period;
                let front = rest.min(width);
                let back = (rest - (period - width)).max(0.0);
                let integral = cycles * width * width + front * (width - front / 2.0) + back * back / 2.0;
                (2.0 * angular_area, starts * integral / advance)
            } else {
                let ring_width = r - root;
                let covered: f64 = (-1..=(length / period).ceil() as i32)
                    .map(|j| {
                        let center = (f64::from(j) + 0.5) * period;
                        ((center + ring_width).min(length) - (center - ring_width).max(0.0)).max(0.0)
                    })
                    .sum();
                (angular_area + circumference * covered, starts * width * covered)
            };
            let removed = if recessed { overlap } else { combined - overlap };
            removed * (r / radius) * depth_step
        })
        .sum()
}

#[test]
fn direct_cross_layouts_rebuild_on_rotated_stock_and_round_trip() -> TestResult {
    use solidcraft_kernel_api::{KnurlGeometry, KnurlRequest, Modelling};
    let radius = 5.0;
    for (height, offset, length) in [(6.0, 0.0, None), (10.0, 2.0, Some(6.0))] {
        let original = cylinder(Vec3::ZERO, Vec3::Z, radius, height)?;
        let stock = kernel::transform(&original, Vec3::new(7., -4., 11.), Vec3::ZERO, Vec3::X, 0.37)?;
        let face = wall(&stock, radius)?;
        for (recessed, expected) in [(false, 26.491919999), (true, 6.552652351)] {
            let request = KnurlRequest {
                geometry: KnurlGeometry::Cross { recessed },
                pitch: 1.0,
                depth: 0.3,
                angle_deg: 90.0,
                offset,
                length,
                reverse: false,
            };
            let result = kernel::Solidcore.knurl(&stock, face, request)?;
            assert_eq!(result.groove_count, 31);
            assert_eq!(result.body.lumps()?.len(), 1);
            assert!(kernel::validity(&result.body).ok());
            let history = result.body.history().ok_or("missing Cross history")?;
            history.check(&result.body, &[&stock])?;
            if recessed || length.is_some() {
                for cap in (0..stock.face_count()).filter(|&i| i != face) {
                    preserved_face(&stock, &result.body, cap)?;
                }
            }
            // Independent radial layer integral of the angular and ring widths.
            let before = stock.volume_at(1e-8).ok_or("stock volume")?;
            let after = result.body.volume_at(1e-8).ok_or("Cross volume")?;
            assert!((before - after - expected).abs() < 1e-6, "unexpected Cross removal {}", before - after);
            let repeat = kernel::Solidcore.knurl(&stock, face, request)?;
            assert_eq!(repeat.body.record(), result.body.record());
            assert_eq!(repeat.body.history(), result.body.history());
            let native = kernel::decode_native_body(&kernel::encode_native_body(&result.body)?)?;
            assert_eq!(native.record(), result.body.record());
            assert_eq!(native.history(), result.body.history());
            let step = kernel::step_import(&kernel::step_export(&[&result.body], "Direct Cross")?)?;
            let [part] = step.bodies.as_slice() else { return Err("STEP must contain one solid".into()) };
            assert!(part.closed && kernel::validity(&part.body).ok());
            assert!((part.body.volume_at(1e-8).ok_or("STEP volume")? - after).abs() < 1e-6);
        }
    }
    Ok(())
}

#[test]
fn direct_cross_refuses_rings_cut_by_band_end() -> TestResult {
    use solidcraft_kernel_api::{KnurlGeometry, KnurlRequest, Modelling};
    let stock = cylinder(Vec3::ZERO, Vec3::Z, 5.0, 5.6)?;
    let face = wall(&stock, 5.0)?;
    for recessed in [false, true] {
        let request = KnurlRequest {
            geometry: KnurlGeometry::Cross { recessed },
            pitch: 1.0,
            depth: 0.3,
            angle_deg: 90.0,
            offset: 0.0,
            length: None,
            reverse: false,
        };
        let err = kernel::Solidcore.knurl(&stock, face, request).err().ok_or("a clipped ring should be refused")?;
        assert!(err.to_string().contains("circumferential groove crosses a band end"));
    }
    Ok(())
}

#[test]
fn planar_knurl_preserves_underside_blend_ancestry_for_all_patterns() -> TestResult {
    use cad_geom::{knurl::{Pattern, planar::Plan}, plane_geom::PlaneGeom};
    use solidcore_record::Plane;
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_6};

    let stock = kernel::box_solid(Vec3::ZERO, Vec3::new(8.0, 8.0, 10.0))?;
    let target = stock.face_at_point(Vec3::new(4.0, 4.0, 10.0))?.ok_or("missing planar cap")?;
    let frame = Plane::new(Vec3::new(0.0, 0.0, 10.0), Vec3::X, Vec3::Y).ok_or("invalid planar frame")?;
    let pick = Vec3::new(4.0, 0.0, 0.0);
    let original = stock.edge_ends(1e-6)?.into_iter().position(|[a, b]| ((a + b) * 0.5).dist(pick) < 1e-7).ok_or("missing underside edge")?;
    let source = EdgeOrigin::Edge { operand: 0, edge: original };
    for (pattern, angle) in [
        (Pattern::Straight, None),
        (Pattern::DiagonalLeft, Some(FRAC_PI_6)),
        (Pattern::DiagonalRight, Some(FRAC_PI_6)),
        (Pattern::DiamondRaised, Some(FRAC_PI_6)),
        (Pattern::DiamondRecessed, Some(FRAC_PI_6)),
        (Pattern::CrossRaised, None),
        (Pattern::CrossRecessed, None),
    ] {
        let plan = Plan::new(pattern, 2.0, 0.3, FRAC_PI_2, 0.0, angle, kernel::knurl::band_tolerance(&stock))?;
        let cut = kernel::knurl::cut_planar(&stock, target, frame, plan, None, 0., pattern, 0.3)?;
        let history = cut.body.history().ok_or("missing unary Knurl history")?;
        let volume = cut.body.volume_at(1e-8).ok_or("missing Knurl volume")?;
        assert_eq!(history.edges.iter().filter(|edge| edge.origins.contains(&source)).count(), 1, "{pattern:?}");
        for blended in [kernel::chamfer(&cut.body, &[pick], 0.35)?, kernel::fillet(&cut.body, &[pick], 0.35)?] {
            let checked = kernel::validity(&blended);
            assert!(checked.ok() && matches!(checked.smlib, Some(kernel::SmlibCheck::Valid)), "{pattern:?}: {checked:?}");
            assert_eq!(blended.lumps()?.len(), 1);
            assert!(blended.volume_at(1e-8).ok_or("missing blend volume")? < volume);
        }
    }
    Ok(())
}

#[test]
fn periodic_diamond_uses_exact_stock_ancestry_for_full_and_interior_bands() -> TestResult {
    use solidcraft_kernel_api::{KnurlGeometry, KnurlRequest, Modelling};

    // Independent radial integration in developed-cylinder coordinates.
    let cases = [(false, 56.060108220758), (true, 14.552062160779)];
    for (recessed, expected_removed) in cases {
        for (height, offset, length) in [(4.2, 0., None), (12.2, 3., Some(4.2))] {
            let stock = cylinder(Vec3::ZERO, Vec3::Z, 15., height)?;
            let face = wall(&stock, 15.)?;
            let result = kernel::Solidcore.knurl(
                &stock, face,
                KnurlRequest {
                    geometry: KnurlGeometry::Diamond { recessed, angle_deg: 30. },
                    pitch: 1., depth: 0.3, angle_deg: 90., offset, length, reverse: false,
                },
            )?;
            assert_eq!(result.groove_count, 82);
            assert_eq!(result.body.lumps()?.len(), 1);
            let checked = kernel::validity(&result.body);
            assert!(checked.ok() && matches!(checked.smlib, Some(kernel::SmlibCheck::Valid)), "{checked:?}");
            let uncut = std::f64::consts::PI * 225. * height;
            let removed = uncut - kernel::smlib_body(&result.body)?.volume(1e-8)?;
            assert!((removed - expected_removed).abs() < 1e-4, "removed {removed}, expected {expected_removed}");
            let history = result.body.history().ok_or("missing Diamond ancestry")?;
            history.check(&result.body, &[&stock])?;
            if length.is_some() {
                for rim in 0..stock.edge_count() {
                    if !matches!(stock.edge_curve_kind(rim), kernel::EdgeCurveKind::Circle { span, .. } if (span.abs() - TAU).abs() < 1e-7) {
                        continue;
                    }
                    let inherited = EdgeOrigin::Edge { operand: 0, edge: rim };
                    let children: Vec<_> = history.edges.iter().enumerate().filter(|(_, edge)| edge.origins.contains(&inherited)).collect();
                    let [(new, _)] = children.as_slice() else { return Err("an unaffected circular rim did not retain one child".into()) };
                    assert!(matches!(result.body.edge_curve_kind(*new), kernel::EdgeCurveKind::Circle { span, .. } if (span.abs() - TAU).abs() < 1e-7));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn tilted_recessed_diamond_uses_the_exact_end_support_and_keeps_uncut_rims() -> TestResult {
    use solidcraft_kernel_api::{KnurlGeometry, KnurlRequest, Modelling};
    let tilt = Vec3::new(0.5, 0., 0.8660254037844386);
    let origin = Vec3::new(12., -3., 8.);
    let stock = cylinder(origin, tilt, 6., 8.2)?;
    let side = wall(&stock, 6.)?;
    for (offset, length, removed) in [(0., None, 10.910876110), (3., Some(5.2), 6.999038176)] {
        let result = kernel::Solidcore.knurl(
            &stock, side, KnurlRequest { geometry: KnurlGeometry::Diamond { recessed: true, angle_deg: 30. },
                pitch: 1., depth: 0.3, angle_deg: 90., offset, length, reverse: false },
        )?;
        let body = result.body;
        assert!(body.has_cached_exact_bounds());
        let bounds = body.exact_bounds()?;
        assert!((bounds.min.y + 9.).abs() < 1e-8 && (bounds.max.y - 3.).abs() < 1e-8);
        let before = kernel::smlib_body(&stock)?.volume(1e-8)?;
        let after = kernel::smlib_body(&body)?.volume(1e-8)?;
        assert!((before-after-removed).abs() < 1.5e-4);
        let ancestry = body.history().ok_or("missing tilted Recessed Diamond ancestry")?;
        ancestry.check(&body,&[&stock])?;
        if offset > 0. {
            let bottom = (0..stock.edge_count()).find(|&edge| matches!(stock.edge_curve_kind(edge),
                kernel::EdgeCurveKind::Circle { center, .. } if center.dist(origin) < 1e-7)).ok_or("missing lower stock rim")?;
            let source = EdgeOrigin::Edge { operand:0, edge:bottom };
            assert_eq!(ancestry.edges.iter().filter(|edge| edge.origins.contains(&source)).count(),1);
        }
        let bytes = kernel::step_export(&[&body], "Tilted Recessed Diamond witness")?;
        let parsed = kernel::step_import(&bytes)?;
        let [part] = parsed.bodies.as_slice() else { return Err("expected one valid tilted Diamond solid".into()); };
        let check = kernel::validity(&part.body);
        assert!(part.closed && check.ok() && matches!(check.smlib, Some(kernel::SmlibCheck::Valid)));
        assert!((kernel::smlib_body(&part.body)?.volume(1e-8)? - after).abs() < 1e-6);
    }
    Ok(())
}

#[test]
fn dense_planar_cross_preserves_sloped_stock_and_both_cutout_boundaries() -> TestResult {
    use cad_geom::{knurl::{Pattern, planar::Plan}, plane_geom::PlaneGeom};
    use solidcore_record::{Loop2, Plane, Region2, Vec2};

    let contour = |coords: &[[f64; 2]]| {
        let points = coords.iter().copied().map(Vec2::from).collect::<Vec<_>>();
        Loop2::polygon(&points)
    };
    let stock_profile = Region2 {
        outer: contour(&[[0.,0.],[64.,2.],[70.,44.],[45.,48.],[39.,28.],[26.,27.],[19.,52.],[3.,46.]]),
        holes: vec![
            contour(&[[6.,5.],[13.,18.],[19.,6.]]),
            contour(&[[47.,21.],[59.,22.],[60.,12.],[53.,7.],[49.,13.]]),
        ],
    };
    let stock_plane = Plane::new(Vec3::ZERO, Vec3::X, Vec3::Y).ok_or("invalid stock frame")?;
    let [stock]: [kernel::Body; 1] = kernel::extrude(&stock_plane, &[stock_profile], 0., 10.)?
        .try_into().map_err(|_| "expected one exact polygonal stock body")?;
    let frame = stock_plane.offset(10.);
    let target = stock.face_at_point(Vec3::new(33., 11., 10.))?.ok_or("missing unsplit cap")?;
    let original = stock.edge_ends(1e-7)?.into_iter().enumerate()
        .filter(|(_, [a, b])| a.z.abs() < 1e-7 && b.z.abs() < 1e-7)
        .map(|(edge, _)| EdgeOrigin::Edge { operand: 0, edge }).collect::<Vec<_>>();
    assert_eq!(original.len(), 16);
    let pattern = Pattern::CrossRecessed;
    let plan = Plan::new(
        pattern, 1., 0.3, std::f64::consts::FRAC_PI_2, 15.0_f64.to_radians(),
        None, kernel::knurl::band_tolerance(&stock),
    )?;
    let cut = kernel::knurl::cut_planar(&stock, target, frame, plan, None, 0., pattern, 0.3)?;
    let validity = kernel::validity(&cut.body);
    assert!(validity.ok() && matches!(validity.smlib, Some(kernel::SmlibCheck::Valid)));
    assert_eq!(cut.body.lumps()?.len(), 1);
    let volume = kernel::smlib_body(&cut.body)?.volume(1e-8)?;
    assert!((24_475. - volume - 87.992276995315).abs() < 1e-6);
    let history = cut.body.history().ok_or("missing dense irregular Knurl history")?;
    history.check(&cut.body, &[&stock])?;
    for origin in original {
        assert_eq!(history.edges.iter().filter(|edge| edge.origins.contains(&origin)).count(), 1);
    }
    let data = kernel::step_export(&[&cut.body], "Planar Knurl on stock with sloped walls and two cutouts")?;
    let read = kernel::step_import(&data)?;
    let [part] = read.bodies.as_slice() else { return Err("STEP split the irregular stock".into()); };
    let validity = kernel::validity(&part.body);
    assert!(part.closed && validity.ok() && matches!(validity.smlib, Some(kernel::SmlibCheck::Valid)));
    assert!((kernel::smlib_body(&part.body)?.volume(1e-8)? - volume).abs() < 1e-6);
    Ok(())
}
