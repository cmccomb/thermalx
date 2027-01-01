#![doc = include_str!("../README.md")]

mod analysis;

pub use analysis::ThermalSolution;
use thiserror::Error;

/// A node handle from a particular thermal network.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct NodeId(usize);

/// A link handle from a particular thermal network.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct LinkId(usize);

/// An invalid model input or an unsolvable thermal balance.
#[derive(Debug, Error, PartialEq)]
pub enum ThermalError {
    #[error("unknown thermal node {0:?}")]
    UnknownNode(NodeId),
    #[error("{0} must be finite")]
    NonFinite(&'static str),
    #[error("{0} must be positive and finite")]
    NonPositive(&'static str),
    #[error("{0} must be nonnegative and finite")]
    Negative(&'static str),
    #[error("thermal link endpoints must be distinct")]
    SameNode,
    #[error("node {0:?} lacks a thermal reference; connect it to a fixed temperature or, for a transient step, a node with heat capacity")]
    Unanchored(NodeId),
    #[error("expected {expected} previous temperatures, got {actual}")]
    WrongTemperatureCount { expected: usize, actual: usize },
    #[error("the thermal balance has no finite, physical solution")]
    InvalidSolution,
}

#[derive(Clone, Debug, Default)]
struct Node {
    fixed_temperature: Option<f64>,
    heat_capacity: f64,
    heat_input: f64,
}

#[derive(Clone, Copy, Debug)]
enum LinkKind {
    Conductance,
    Advection,
}

#[derive(Clone, Copy, Debug)]
struct Link {
    from: NodeId,
    to: NodeId,
    coefficient: f64,
    kind: LinkKind,
}

/// A linear lumped network using kelvins, watts, joules, and seconds.
///
/// Nodes are isothermal. Links either exchange heat in both directions or
/// convey a prescribed upstream temperature to a downstream mixing volume.
/// Pass node and link handles only to the network that created them or a clone
/// of that network.
#[derive(Clone, Debug, Default)]
pub struct ThermalNetwork {
    nodes: Vec<Node>,
    links: Vec<Link>,
}

impl ThermalNetwork {
    /// Creates an empty network.
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds a free temperature node with zero heat capacity and zero input.
    pub fn add_node(&mut self) -> NodeId {
        let id = NodeId(self.nodes.len());
        self.nodes.push(Node::default());
        id
    }

    /// Adds a boundary held at one temperature in kelvins.
    pub fn add_fixed_node(&mut self, temperature: f64) -> Result<NodeId, ThermalError> {
        nonnegative(temperature, "temperature")?;
        let id = self.add_node();
        self.nodes[id.0].fixed_temperature = Some(temperature);
        Ok(id)
    }

    /// Sets a boundary temperature in kelvins. Pass `None` to free the node.
    pub fn set_temperature(
        &mut self,
        node: NodeId,
        temperature: Option<f64>,
    ) -> Result<(), ThermalError> {
        if let Some(temperature) = temperature {
            nonnegative(temperature, "temperature")?;
        }
        self.node_mut(node)?.fixed_temperature = temperature;
        Ok(())
    }

    /// Sets the applied heat in watts. Positive adds heat. Negative removes heat.
    pub fn set_heat_input(&mut self, node: NodeId, watts: f64) -> Result<(), ThermalError> {
        if !watts.is_finite() {
            return Err(ThermalError::NonFinite("heat input"));
        }
        self.node_mut(node)?.heat_input = watts;
        Ok(())
    }

    /// Sets heat capacity in J/K. A zero capacity makes the node algebraic.
    ///
    /// Heat capacity participates only in a transient step at a free node.
    pub fn set_heat_capacity(&mut self, node: NodeId, capacity: f64) -> Result<(), ThermalError> {
        nonnegative(capacity, "heat capacity")?;
        self.node_mut(node)?.heat_capacity = capacity;
        Ok(())
    }

    /// Adds a bidirectional thermal conductance in W/K.
    pub fn add_conductance(
        &mut self,
        from: NodeId,
        to: NodeId,
        conductance: f64,
    ) -> Result<LinkId, ThermalError> {
        if !conductance.is_finite() || conductance <= 0.0 {
            return Err(ThermalError::NonPositive("thermal conductance"));
        }
        self.add_link(from, to, conductance, LinkKind::Conductance)
    }

    /// Adds a directed stream with a heat capacity rate in W/K (`mass_flow * cp`).
    ///
    /// The stream adds `rate * (T_upstream - T_downstream)` to the downstream
    /// heat balance. The model assumes perfect mixing and that fluid leaves the
    /// downstream node at its local temperature with total outgoing mass flow
    /// equal to incoming mass flow. Supply the stream rates from a mass-balanced
    /// flow model and orient the endpoints along the actual flow. Zero is valid
    /// and contributes no heat transfer.
    pub fn add_advection(
        &mut self,
        upstream: NodeId,
        downstream: NodeId,
        heat_capacity_rate: f64,
    ) -> Result<LinkId, ThermalError> {
        nonnegative(heat_capacity_rate, "stream heat capacity rate")?;
        self.add_link(
            upstream,
            downstream,
            heat_capacity_rate,
            LinkKind::Advection,
        )
    }

    /// Computes the steady nodal temperatures, link rates, and boundary heat.
    pub fn solve_steady(&self) -> Result<ThermalSolution, ThermalError> {
        self.solve(None)
    }

    /// Advances one backward-Euler step, using the current model inputs.
    ///
    /// Supply the previous temperatures in node insertion order, including
    /// boundary values. Boundary and zero-capacity node values are solved
    /// directly at the new time. Use [`ThermalSolution::temperatures`] for
    /// subsequent steps.
    pub fn step(
        &self,
        previous_temperatures: &[f64],
        seconds: f64,
    ) -> Result<ThermalSolution, ThermalError> {
        if !seconds.is_finite() || seconds <= 0.0 {
            return Err(ThermalError::NonPositive("time step"));
        }
        if previous_temperatures.len() != self.nodes.len() {
            return Err(ThermalError::WrongTemperatureCount {
                expected: self.nodes.len(),
                actual: previous_temperatures.len(),
            });
        }
        for &temperature in previous_temperatures {
            nonnegative(temperature, "previous temperature")?;
        }
        self.solve(Some((previous_temperatures, seconds)))
    }

    fn node_mut(&mut self, node: NodeId) -> Result<&mut Node, ThermalError> {
        self.nodes
            .get_mut(node.0)
            .ok_or(ThermalError::UnknownNode(node))
    }

    fn add_link(
        &mut self,
        from: NodeId,
        to: NodeId,
        coefficient: f64,
        kind: LinkKind,
    ) -> Result<LinkId, ThermalError> {
        for node in [from, to] {
            if node.0 >= self.nodes.len() {
                return Err(ThermalError::UnknownNode(node));
            }
        }
        if from == to {
            return Err(ThermalError::SameNode);
        }
        let id = LinkId(self.links.len());
        self.links.push(Link {
            from,
            to,
            coefficient,
            kind,
        });
        Ok(id)
    }
}

fn nonnegative(value: f64, name: &'static str) -> Result<(), ThermalError> {
    if !value.is_finite() || value < 0.0 {
        return Err(ThermalError::Negative(name));
    }
    Ok(())
}
