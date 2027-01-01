# thermalx

Steady and transient analysis of lumped thermal networks in Rust.

Part of the [EngX solver suite](https://github.com/cmccomb/engx).

Rust **1.87+**.

## Quick start

```toml
[dependencies]
thermalx = "0.1"
```

```rust
use thermalx::ThermalNetwork;

fn main() -> Result<(), thermalx::ThermalError> {
    let mut model = ThermalNetwork::new();
    let ambient = model.add_fixed_node(293.15)?;
    let component = model.add_node();
    model.set_heat_input(component, 20.0)?;
    model.add_conductance(component, ambient, 2.0)?;

    let result = model.solve_steady()?;
    assert!((result.temperature(component).unwrap() - 303.15).abs() < 1e-9);
    assert!((result.boundary_heat_rate(ambient).unwrap() + 20.0).abs() < 1e-9);
    Ok(())
}
```

## Capabilities

- Solve steady temperatures and heat rates for fixed-temperature boundaries,
  applied heat, and linear conductances.
- Model perfectly mixed fluid nodes with prescribed flow and specific heat.
  Directed streams consume heat capacity rates in W/K.
- Give nodes thermal mass and advance them in time with backward Euler.
  Zero-capacity nodes satisfy their algebraic heat balances each step.

Use kelvins, watts, W/K, J/K, and seconds. Model convection with a specified
conductance such as `h * area`. Material properties and stream rates are inputs
to each solve. The dense solve is intended for lumped networks.

## Cookbook

Run [conduction and warm-up recipes](COOKBOOK.md) with this crate alone.
The [EngX cookbook](https://github.com/cmccomb/engx/blob/main/COOKBOOK.md)
combines it with electrical and hydraulic solves.

## License

[MIT](LICENSE)
