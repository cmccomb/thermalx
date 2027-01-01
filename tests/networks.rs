use thermalx::{ThermalError, ThermalNetwork};

#[test]
fn prescribed_streams_mix_by_heat_capacity_rate() {
    let mut model = ThermalNetwork::new();
    let warm = model.add_fixed_node(330.0).unwrap();
    let cool = model.add_fixed_node(290.0).unwrap();
    let mixed = model.add_node();
    let warm_stream = model.add_advection(warm, mixed, 4.0).unwrap();
    let cool_stream = model.add_advection(cool, mixed, 12.0).unwrap();

    let solution = model.solve_steady().unwrap();
    assert!((solution.temperature(mixed).unwrap() - 300.0).abs() < 1e-10);
    assert!((solution.link_heat_rate(warm_stream).unwrap() - 120.0).abs() < 1e-10);
    assert!((solution.link_heat_rate(cool_stream).unwrap() + 120.0).abs() < 1e-10);
}

#[test]
fn closed_advection_loop_needs_a_reference_even_with_an_outflow() {
    let mut model = ThermalNetwork::new();
    let first = model.add_node();
    let second = model.add_node();
    let outlet = model.add_fixed_node(290.0).unwrap();
    model.add_advection(first, second, 3.0).unwrap();
    model.add_advection(second, first, 2.0).unwrap();
    model.add_advection(second, outlet, 1.0).unwrap();
    model.add_advection(outlet, first, 0.0).unwrap();

    assert_eq!(
        model.solve_steady().unwrap_err(),
        ThermalError::Unanchored(first)
    );
}

#[test]
fn insulated_capacity_stores_all_applied_heat() {
    let mut model = ThermalNetwork::new();
    let part = model.add_node();
    model.set_heat_capacity(part, 4.0).unwrap();
    model.set_heat_input(part, 10.0).unwrap();

    assert_eq!(
        model.solve_steady().unwrap_err(),
        ThermalError::Unanchored(part)
    );
    let result = model.step(&[300.0], 2.0).unwrap();
    assert_eq!(result.temperature(part), Some(305.0));
}

#[test]
fn algebraic_node_uses_updated_boundary_in_a_transient_step() {
    let mut model = ThermalNetwork::new();
    let room = model.add_fixed_node(280.0).unwrap();
    let case = model.add_node();
    let core = model.add_node();
    model.set_heat_capacity(core, 8.0).unwrap();
    model.add_conductance(core, case, 4.0).unwrap();
    model.add_conductance(case, room, 4.0).unwrap();
    model.set_temperature(room, Some(290.0)).unwrap();

    let result = model.step(&[280.0, 290.0, 300.0], 4.0).unwrap();
    // Two conductances in series give 2 W/K, equal to the step's C/dt.
    assert!((result.temperature(core).unwrap() - 295.0).abs() < 1e-10);
    assert!((result.temperature(case).unwrap() - 292.5).abs() < 1e-10);
    assert_eq!(result.temperature(room), Some(290.0));
}

#[test]
fn invalid_inputs_are_reported() {
    let mut model = ThermalNetwork::new();
    let a = model.add_node();
    let b = model.add_node();
    assert!(model.add_fixed_node(-1.0).is_err());
    assert!(model.set_heat_capacity(a, f64::NAN).is_err());
    assert!(model.set_heat_input(a, f64::INFINITY).is_err());
    assert!(model.add_conductance(a, b, 0.0).is_err());
    assert!(model.add_advection(a, b, -1.0).is_err());
    assert_eq!(model.add_advection(a, a, 1.0), Err(ThermalError::SameNode));
    assert!(model.step(&[300.0], 1.0).is_err());
    assert!(model.step(&[300.0, 300.0], 0.0).is_err());
}
