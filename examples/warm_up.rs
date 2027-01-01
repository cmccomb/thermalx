use thermalx::{ThermalError, ThermalNetwork};

fn main() -> Result<(), ThermalError> {
    let room_temperature = 293.15;
    let heat_input = 20.0;
    let conductance = 2.0;
    let heat_capacity = 100.0;

    let mut model = ThermalNetwork::new();
    let ambient = model.add_fixed_node(room_temperature)?;
    let part = model.add_node();
    let link = model.add_conductance(part, ambient, conductance)?;
    model.set_heat_capacity(part, heat_capacity)?;
    model.set_heat_input(part, heat_input)?;

    let mut field = model.solve_steady()?;
    let steady_rise = field.temperature(part).unwrap() - room_temperature;
    assert!((steady_rise - heat_input / conductance).abs() < 1e-9);

    let mut previous = vec![room_temperature; 2];
    for _ in 0..50 {
        field = model.step(&previous, 1.0)?;
        let current = field.temperature(part).unwrap();
        let stored = heat_capacity * (current - previous[1]);
        let leaving = field.link_heat_rate(link).unwrap();
        assert!((heat_input - leaving - stored).abs() < 1e-8);
        previous.copy_from_slice(field.temperatures());
    }

    let rise = field.temperature(part).unwrap() - room_temperature;
    let exact_rise = steady_rise * (1.0 - (-50.0 * conductance / heat_capacity).exp());
    assert!((rise - exact_rise).abs() < 0.05);
    println!("Temperature rise at 50 s: {rise:.2} K. Steady rise: {steady_rise:.2} K.");
    Ok(())
}
