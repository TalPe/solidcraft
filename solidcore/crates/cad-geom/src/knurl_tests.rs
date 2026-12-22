use crate::knurl::{CylinderChart, Input, Pattern, Plan, Refusal};
use cad_values::Vec3;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const EPS: f64 = 1.0e-10;

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= EPS,
        "expected {expected}, got {actual}"
    );
}

fn reference(pattern: Pattern, helix_angle: Option<f64>) -> Input {
    Input {
        pattern,
        radius: 15.0,
        height: 28.0,
        pitch: 1.0,
        depth: 0.3,
        angle: FRAC_PI_2,
        helix_angle,
        offset: 3.0,
        length: 20.0,
        phase: 0.0,
        protected_radius: 0.0,
        tolerance: 1.0e-9,
        max_grooves: 500,
        max_intersections: 20_000,
    }
}

#[test]
fn straight_chart_matches_the_analytic_radial_volume() {
    let plan = Plan::new(reference(Pattern::Straight, None)).unwrap();
    let [Some(family), None] = plan.families() else {
        panic!("expected one circumferentially indexed family");
    };
    assert_eq!(family.count(), 94);
    close(family.normal_pitch(), TAU * 15.0 / 94.0);
    close(
        family.circumferential_pitch().unwrap(),
        family.normal_pitch(),
    );
    assert!(family.lead().is_none());
    assert_eq!(plan.band(), [3.0, 23.0]);
    close(plan.root_radius(), 14.7);

    // A circular sector minus the triangles from the root to the mouths
    // gives the area removed by the two planar flanks.
    let half_angle = PI / 4.0;
    let mouth = half_angle - (14.7 / 15.0 * half_angle.sin()).asin();
    let expected = 94.0 * 20.0 * (225.0 * mouth - 14.7 * 15.0 * mouth.sin());
    close(plan.one_family_removed_volume().unwrap(), expected);
    assert_eq!(plan.intersection_count(), 0);
}

#[test]
fn diagonal_families_close_and_mirror_in_the_developed_chart() {
    let beta = PI / 6.0;
    let right = Plan::new(reference(Pattern::DiagonalRight, Some(beta))).unwrap();
    let left = Plan::new(reference(Pattern::DiagonalLeft, Some(beta))).unwrap();
    let [Some(family), None] = right.families() else {
        panic!("expected one helical family");
    };
    let circumference = TAU * 15.0;
    assert_eq!(family.count(), 82);
    close(
        family.circumferential_pitch().unwrap(),
        circumference / 82.0,
    );
    close(family.normal_pitch(), circumference * beta.cos() / 82.0);
    close(family.lead().unwrap(), circumference / beta.tan());

    // A positive winding advances circumferentially with the axis.
    let relative_z = 0.32;
    let x = relative_z * beta.tan();
    let z = right.band()[0] + relative_z;
    let right_center = right.removal_at(x, z).unwrap().unwrap();
    close(right_center, 0.3);
    close(
        right.removal_at(x + circumference, z).unwrap().unwrap(),
        0.3,
    );
    close(left.removal_at(-x, z).unwrap().unwrap(), 0.3);
    close(left.removal_at(x, z).unwrap().unwrap(), 0.0);

    assert_eq!(right.removal_at(x, 2.0).unwrap(), None);
    assert_eq!(right.removal_at(x, 24.0).unwrap(), None);
    assert!(right.removal_at(f64::NAN, z).is_err());
}

#[test]
fn diamond_raised_cuts_connected_channels_and_recessed_cuts_intersections() {
    let beta = PI / 6.0;
    let raised = Plan::new(reference(Pattern::DiamondRaised, Some(beta))).unwrap();
    let recessed = Plan::new(reference(Pattern::DiamondRecessed, Some(beta))).unwrap();
    let relative_z = 0.32;
    let x = relative_z * beta.tan();
    let z = raised.band()[0] + relative_z;
    close(raised.removal_at(x, z).unwrap().unwrap(), 0.3);
    close(recessed.removal_at(x, z).unwrap().unwrap(), 0.0);

    let count = recessed.intersection_count();
    assert_eq!(count, 1722);
    assert_eq!(count, raised.intersection_count());
    assert!(recessed.intersection(count).is_none());
    assert!(recessed.one_family_removed_volume().is_none());
    for index in [0, count / 2, count - 1] {
        let [x, z] = recessed.intersection(index).unwrap();
        assert!((0.0..TAU * 15.0).contains(&x));
        assert!((3.0..=23.0).contains(&z));
        close(raised.removal_at(x, z).unwrap().unwrap(), 0.3);
        close(recessed.removal_at(x, z).unwrap().unwrap(), 0.3);
    }
}

#[test]
fn cross_has_an_axial_family_and_a_distinct_ring_family() {
    let raised = Plan::new(reference(Pattern::CrossRaised, None)).unwrap();
    let recessed = Plan::new(reference(Pattern::CrossRecessed, None)).unwrap();
    let [Some(axial), Some(rings)] = raised.families() else {
        panic!("expected axial and ring families");
    };
    assert_eq!(axial.count(), 94);
    assert!(rings.circumferential_pitch().is_none());
    assert!(rings.lead().is_none());
    close(rings.normal_pitch(), axial.normal_pitch());

    let count = recessed.intersection_count();
    assert_eq!(count, 1880);
    assert_eq!(count, raised.intersection_count());
    assert!(recessed.intersection(count).is_none());
    let [x, z] = recessed.intersection(count / 2).unwrap();
    close(recessed.removal_at(x, z).unwrap().unwrap(), 0.3);
    let between_axial_grooves = x + axial.normal_pitch() / 2.0;
    close(
        raised
            .removal_at(between_axial_grooves, z)
            .unwrap()
            .unwrap(),
        0.3,
    );
    close(
        recessed
            .removal_at(between_axial_grooves, z)
            .unwrap()
            .unwrap(),
        0.0,
    );
}

#[test]
fn plan_refuses_invalid_geometry_and_excessive_counts() {
    let straight = reference(Pattern::Straight, None);
    let diamond = reference(Pattern::DiamondRaised, Some(PI / 6.0));
    for input in [
        Input {
            pitch: f64::NAN,
            ..straight
        },
        Input {
            radius: f64::INFINITY,
            ..straight
        },
        Input {
            phase: f64::NAN,
            ..straight
        },
        Input {
            angle: PI,
            ..straight
        },
        Input {
            length: 26.0,
            ..straight
        },
        Input {
            pitch: 0.5,
            ..straight
        },
        Input {
            protected_radius: 14.71,
            ..straight
        },
        Input {
            max_grooves: 93,
            ..straight
        },
        Input {
            max_intersections: 1,
            ..diamond
        },
        Input {
            helix_angle: Some(FRAC_PI_2),
            ..diamond
        },
    ] {
        assert!(Plan::new(input).is_err());
    }
}

#[test]
fn chart_round_trips_a_rotated_translated_cylinder_and_refuses_the_axis() {
    let origin = Vec3::new(1.0, 2.0, 3.0);
    let axis = Vec3::new(0.0, 0.6, 0.8);
    let radial = Vec3::new(1.0, 0.0, 0.0);
    let chart = CylinderChart::new(origin, axis, radial, 15.0, 1.0e-9).unwrap();

    let x = 15.0 * FRAC_PI_2;
    let world = chart.to_world(x, 4.0, 14.7).unwrap();
    close(world.x, 1.0);
    close(world.y, 16.16);
    close(world.z, -2.62);
    let point = chart.from_world(world).unwrap();
    close(point.x, x);
    close(point.z, 4.0);
    close(point.radius, 14.7);
    assert!(chart.from_world(origin).is_err());
    assert!(CylinderChart::new(origin, axis, axis, 15.0, 1.0e-9).is_err());
}

#[test]
fn integer_fit_uses_positive_half_ties_and_keeps_requested_pitch() {
    let input = reference(Pattern::Straight, None);
    let radius = 1.0 / TAU;
    assert_eq!(TAU * radius, 1.0);
    for (pitch, expected) in [(0.4, 3), (0.400000000000001, 2)] {
        let plan = Plan::new(Input {
            radius,
            pitch,
            depth: 0.005,
            ..input
        })
        .unwrap();
        let [Some(family), None] = plan.families() else {
            panic!("expected one angular family");
        };
        assert_eq!(family.count(), expected);
        assert_eq!(plan.requested_pitch().to_bits(), pitch.to_bits());
        close(family.normal_pitch(), 1.0 / f64::from(expected));
    }
}

#[test]
fn forty_five_degree_families_keep_their_own_density_and_hand() {
    let beta = PI / 4.0;
    let diag = Plan::new(reference(Pattern::DiagonalRight, Some(beta))).unwrap();
    let [Some(family), None] = diag.families() else {
        panic!("expected one angular family");
    };
    assert_eq!(family.count(), 67);
    close(family.lead().unwrap(), 30.0 * PI);
    close(family.normal_pitch(), (30.0 * PI / 67.0) / 2.0_f64.sqrt());
    close(diag.one_family_removed_volume().unwrap(), 166.712601344585);

    let diamond = Plan::new(reference(Pattern::DiamondRaised, Some(beta))).unwrap();
    assert_eq!(diamond.intersection_count(), 1943);
    let [Some(left), Some(right)] = diamond.families() else {
        panic!("expected two angular families");
    };
    close(left.slope().unwrap(), -1.0);
    close(right.slope().unwrap(), 1.0);
    let cross = Plan::new(reference(Pattern::CrossRaised, None)).unwrap();
    let [Some(axial), Some(rings)] = cross.families() else {
        panic!("expected an axial family and rings");
    };
    close(axial.slope().unwrap(), 0.0);
    assert_eq!(rings.slope(), None);
}

#[test]
fn shifted_pattern_is_repeatable_at_the_seam_and_across_a_whole_turn() {
    let input = reference(Pattern::DiamondRecessed, Some(PI / 6.0));
    let plan = Plan::new(Input {
        phase: 0.237,
        ..input
    })
    .unwrap();
    let repeat = Plan::new(Input {
        phase: 0.237,
        ..input
    })
    .unwrap();
    let shifted = Plan::new(Input {
        phase: 0.237 + plan.circumference(),
        ..input
    })
    .unwrap();
    for (x, z) in [(0.0, 3.0), (0.023, 3.13), (1.27, 12.8), (-0.4, 22.8)] {
        let depth = plan.removal_at(x, z).unwrap().unwrap();
        assert_eq!(
            depth.to_bits(),
            repeat.removal_at(x, z).unwrap().unwrap().to_bits()
        );
        close(depth, shifted.removal_at(x, z).unwrap().unwrap());
        close(
            depth,
            plan.removal_at(x + plan.circumference(), z)
                .unwrap()
                .unwrap(),
        );
    }
    let [x, z] = plan.intersection(0).unwrap();
    close(x, 0.237);
    close(z, 3.0);
    close(plan.removal_at(x, z).unwrap().unwrap(), 0.3);
}

#[test]
fn clipping_snaps_stock_rims_and_refuses_unresolved_families() {
    let nominal = reference(Pattern::DiamondRaised, Some(PI / 6.0));
    let full = Plan::new(Input {
        offset: 0.5e-9,
        length: 28.0,
        ..nominal
    })
    .unwrap();
    assert_eq!(full.band(), [0.0, 28.0]);
    assert!(full.removal_at(0.2, -1e-12).unwrap().is_none());
    assert!(full.removal_at(0.2, 28.0).unwrap().is_some());

    for (input, error) in [
        (
            Input {
                helix_angle: Some(1e-20),
                ..nominal
            },
            Refusal::Land,
        ),
        (
            Input {
                pitch: f64::MIN_POSITIVE,
                ..nominal
            },
            Refusal::GrooveLimit,
        ),
        (
            Input {
                depth: 15.0,
                ..nominal
            },
            Refusal::Wall,
        ),
        (
            Input {
                max_intersections: 1721,
                ..nominal
            },
            Refusal::IntersectionLimit,
        ),
        (
            Input {
                angle: 1e-20,
                ..nominal
            },
            Refusal::Land,
        ),
    ] {
        assert_eq!(Plan::new(input).unwrap_err(), error);
    }
}

#[test]
fn cross_can_clip_a_pocket_before_its_ring_center_enters_the_band() {
    let input = reference(Pattern::CrossRecessed, None);
    assert_eq!(
        Plan::new(Input {
            length: 0.1,
            ..input
        })
        .unwrap_err(),
        Refusal::Band,
    );
    let plan = Plan::new(Input {
        length: 0.3,
        ..input
    })
    .unwrap();
    assert_eq!(plan.intersection_count(), 0);
    assert!(plan.intersection(0).is_none());
    assert!(plan.removal_at(0.0, 3.3).unwrap().unwrap() > 0.0);
    close(plan.removal_at(0.0, 3.0).unwrap().unwrap(), 0.0);
}

#[test]
fn cosmetic_relief_stays_on_the_source_faces_and_clips_both_sides_of_the_seam() {
    use crate::knurl::marking::relief_mesh;

    let chart = CylinderChart::new(Vec3::ZERO, Vec3::Z, Vec3::X, 15.0, EPS).unwrap();
    let points = [(-1.3, 0.0), (1.3, 0.0), (1.3, 28.0), (-1.3, 28.0)];
    let mesh = cad_mesh::Mesh {
        positions: points.map(|(x, z)| chart.to_world(x, z, 15.0).unwrap()).to_vec(),
        normals: vec![Vec3::X; 4],
        triangles: vec![[0, 1, 2], [0, 2, 3]],
        tri_face: vec![2, 2],
        ..Default::default()
    };
    let raised = Plan::new(reference(Pattern::DiamondRaised, Some(PI / 6.0))).unwrap();
    let recessed = Plan::new(reference(Pattern::DiamondRecessed, Some(PI / 6.0))).unwrap();
    let shade = |plan| relief_mesh(&mesh, &[(2, plan, chart)], 180_000).unwrap();
    let raised = shade(raised);
    let recessed = shade(recessed);
    assert_eq!(raised.tri_face, recessed.tri_face);
    assert_ne!(raised.normals, recessed.normals);
    assert_eq!(raised.positions, recessed.positions);
    let mut changed = [false; 2];
    for (position, normal) in raised.positions.iter().zip(&raised.normals) {
        close(position.x, mesh.positions[0].x);
        if position.z < 3.0 - EPS || position.z > 23.0 + EPS {
            assert_eq!(*normal, Vec3::X);
        } else if *normal != Vec3::X {
            changed[usize::from(position.y >= 0.0)] = true;
        }
    }
    assert_eq!(changed, [true; 2]);
}

fn planar(pattern: Pattern, rotation: f64) -> crate::knurl::planar::Plan {
    let skew = matches!(
        pattern,
        Pattern::DiagonalLeft
            | Pattern::DiagonalRight
            | Pattern::DiamondRaised
            | Pattern::DiamondRecessed
    )
    .then_some(PI / 6.0);
    crate::knurl::planar::Plan::new(pattern, 1.0, 0.3, FRAC_PI_2, rotation, skew, 1.0e-9).unwrap()
}

#[test]
fn planar_lattice_keeps_true_pitch_and_mirrors_the_two_diagonals() {
    use cad_values::Vec2;

    let straight = planar(Pattern::Straight, 0.0);
    close(straight.pitch(), 1.0);
    close(straight.half_mouth(), 0.3);
    close(straight.removal_at(Vec2::new(25.0, -3.0)).unwrap(), 0.3);
    close(straight.removal_at(Vec2::new(-50.0, 2.125)).unwrap(), 0.175);
    close(straight.removal_at(Vec2::new(0.0, -0.5)).unwrap(), 0.0);
    let angle = PI / 6.0;
    let left = planar(Pattern::DiagonalLeft, 0.0);
    let right = planar(Pattern::DiagonalRight, 0.0);
    let center = Vec2::new(angle.cos() * 19.0, angle.sin() * 19.0);
    close(right.removal_at(center).unwrap(), 0.3);
    close(
        left.removal_at(Vec2::new(center.x, -center.y)).unwrap(),
        0.3,
    );
    let rotated = planar(Pattern::Straight, FRAC_PI_2);
    close(rotated.removal_at(Vec2::new(0.1, 36.0)).unwrap(), 0.2);
}

#[test]
fn planar_cross_and_diamond_own_intersections_by_polarity() {
    use cad_values::Vec2;

    for (raised, recessed, channel) in [
        (
            Pattern::CrossRaised,
            Pattern::CrossRecessed,
            Vec2::new(0.5, 0.0),
        ),
        (
            Pattern::DiamondRaised,
            Pattern::DiamondRecessed,
            Vec2::new(0.5 * (PI / 6.0).cos(), 0.25),
        ),
    ] {
        let raised = planar(raised, 0.0);
        let recessed = planar(recessed, 0.0);
        close(raised.removal_at(Vec2::ZERO).unwrap(), 0.3);
        close(recessed.removal_at(Vec2::ZERO).unwrap(), 0.3);
        close(raised.removal_at(channel).unwrap(), 0.3);
        close(recessed.removal_at(channel).unwrap(), 0.0);
    }

    // Independent volume per unit-area square of the Cross lattice. At depth
    // d, the fraction covered by both families is [2(mouth - d)]².
    for (pattern, expected) in [
        (Pattern::CrossRecessed, 0.036),
        (Pattern::CrossRaised, 0.144),
    ] {
        let plan = planar(pattern, 0.0);
        let n = 800;
        let step = 1.0 / f64::from(n);
        let observed = (0..n)
            .flat_map(|x| {
                (0..n).map(move |y| {
                    Vec2::new((f64::from(x) + 0.5) * step, (f64::from(y) + 0.5) * step)
                })
            })
            .map(|sample| plan.removal_at(sample).unwrap() * step * step)
            .sum::<f64>();
        assert!(
            (observed - expected).abs() < 1.0e-6,
            "{pattern:?}: {observed}"
        );
    }
}

#[test]
fn planar_enumeration_admits_500_and_refuses_degenerate_or_hostile_inputs() {
    use cad_values::Vec2;

    let plan = planar(Pattern::Straight, 0.0);
    assert_eq!(
        plan.indices([-249.5, 250.5], 500).unwrap(),
        Some([-249, 250])
    );
    assert_eq!(
        plan.indices([-250.5, 250.5], 500),
        Err(Refusal::GrooveLimit)
    );
    assert_eq!(plan.indices([0.35, 0.65], 500).unwrap(), None);
    assert_eq!(plan.indices([0.2, 0.4], 500).unwrap(), Some([0, 0]));
    assert_eq!(
        plan.indices([f64::NAN, 0.0], 500),
        Err(Refusal::InvalidSize)
    );
    assert_eq!(
        plan.removal_at(Vec2::new(0.0, f64::INFINITY)),
        Err(Refusal::InvalidSize)
    );
    assert_eq!(
        plan.removal_at(Vec2::new(0.0, 1.0e20)),
        Err(Refusal::InvalidSize)
    );
    use crate::knurl::planar::Plan;
    assert!(matches!(
        Plan::new(Pattern::CrossRecessed, 0.5, 0.3, FRAC_PI_2, 0.0, None, EPS),
        Err(Refusal::Land)
    ));
    assert!(matches!(
        Plan::new(
            Pattern::DiamondRaised,
            1.0,
            0.3,
            FRAC_PI_2,
            0.0,
            Some(1e-12),
            EPS
        ),
        Err(Refusal::Land)
    ));
}
