use thermalx::{ThermalError, ThermalNetwork};

fn main() -> Result<(), ThermalError> {
    let mut model = ThermalNetwork::new();
    let ambient = model.add_fixed_node(293.15)?;
    let case = model.add_node();
    let core = model.add_node();

    model.add_conductance(core, case, 0.5)?;
    let case_to_air = model.add_conductance(case, ambient, 1.0)?;
    model.set_heat_input(core, 20.0)?;

    let result = model.solve_steady()?;
    let core_c = result.temperature(core).unwrap() - 273.15;
    let case_c = result.temperature(case).unwrap() - 273.15;
    let heat_loss = result.link_heat_rate(case_to_air).unwrap();
    assert!((core_c - 80.0).abs() < 1e-9);
    assert!((case_c - 40.0).abs() < 1e-9);
    assert!((heat_loss - 20.0).abs() < 1e-9);
    assert!((result.boundary_heat_rate(ambient).unwrap() + heat_loss).abs() < 1e-9);

    println!("Core {core_c:.1} °C, case {case_c:.1} °C, heat to ambient {heat_loss:.1} W");
    Ok(())
}
