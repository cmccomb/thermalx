# thermalx cookbook

Each recipe can run from a checkout of this crate. The Rust sources show the
inputs, solve, and numerical checks.

## Heat loss through an enclosure

### Problem

Find the temperatures inside a powered component and on its case.

### Run

```sh
cargo run --locked --example steady_heat_loss
```

[Runnable Rust source](examples/steady_heat_loss.rs)

### Inputs and units

The core generates 20 W. Core-to-case conductance is 0.5 W/K and case-to-air
conductance is 1 W/K. The ambient boundary is 293.15 K (20 °C).

### Expected results

The core is 80 °C, the case is 40 °C, and 20 W reaches ambient. The example
checks both temperatures and that the boundary absorbs the applied power.

### How it works

The same 20 W crosses each conductance. The drops are 40 K and 20 K,
respectively. Start with an isothermal node for each region whose temperature
you need to report.

### Combine with EngX

Use [circuitx](https://github.com/cmccomb/circuitx) branch power as the heat
input and [fluidx](https://github.com/cmccomb/fluidx) flow to calculate the
coolant stream's heat capacity rate. See the
[resistive flow heater](https://github.com/cmccomb/engx/blob/main/examples/resistive_flow_heater.md).

## Warm-up of a component

### Problem

Estimate component temperature after a step in electrical power.

### Run

```sh
cargo run --locked --example warm_up
```

[Runnable Rust source](examples/warm_up.rs)

### Inputs and units

Apply 20 W at time zero to a part with heat capacity 100 J/K and conductance
2 W/K to a room at 293.15 K. The part starts at room temperature. Step by 1 s.

### Expected results

The part warms by about 6.28 K after 50 s and approaches a 10 K steady rise.
The example compares the transient with the analytical exponential response
and checks the stored and escaping heat at each step.

### How it works

The time constant is the heat capacity divided by conductance, or 50 s.
`step` updates free nodes using the heat balance at the end of the interval.
Reduce the step size to check time discretization error.

### Combine with EngX

At each step, pass absorbed power from [circuitx](https://github.com/cmccomb/circuitx)
to the powered node. The [resistive flow heater](https://github.com/cmccomb/engx/blob/main/examples/resistive_flow_heater.md)
demonstrates this handoff with cooling from a fluid network.
