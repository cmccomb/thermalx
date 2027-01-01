use nalgebra::{DMatrix, DVector};

use crate::{LinkId, LinkKind, NodeId, ThermalError, ThermalNetwork};

/// A temperature field and its associated heat rates.
#[derive(Clone, Debug)]
pub struct ThermalSolution {
    temperatures: Vec<f64>,
    link_heat_rates: Vec<f64>,
    boundary_heat_rates: Vec<Option<f64>>,
}

impl ThermalSolution {
    /// Returns the temperature of a node in kelvins.
    pub fn temperature(&self, node: NodeId) -> Option<f64> {
        self.temperatures.get(node.0).copied()
    }

    /// Returns temperatures in node insertion order, in kelvins.
    pub fn temperatures(&self) -> &[f64] {
        &self.temperatures
    }

    /// Returns the heat rate in watts associated with a link's endpoints.
    ///
    /// For a conductance, positive means heat moves from start to end. For
    /// advection, positive means the incoming stream warms the downstream node.
    pub fn link_heat_rate(&self, link: LinkId) -> Option<f64> {
        self.link_heat_rates.get(link.0).copied()
    }

    /// Returns the heat the temperature boundary adds to the network, in watts.
    ///
    /// Negative means the boundary removes heat. Free nodes return `None`.
    pub fn boundary_heat_rate(&self, node: NodeId) -> Option<f64> {
        self.boundary_heat_rates.get(node.0).copied().flatten()
    }
}

impl ThermalNetwork {
    pub(crate) fn solve(
        &self,
        step: Option<(&[f64], f64)>,
    ) -> Result<ThermalSolution, ThermalError> {
        let count = self.nodes.len();
        let storage = self
            .nodes
            .iter()
            .map(|node| match (step, node.fixed_temperature) {
                (Some((_, seconds)), None) => node.heat_capacity / seconds,
                _ => 0.0,
            })
            .collect::<Vec<_>>();
        self.check_references(&storage)?;

        // Work in temperature differences relative to one reference.
        let reference = self
            .nodes
            .iter()
            .find_map(|node| node.fixed_temperature)
            .or_else(|| step.and_then(|(previous, _)| previous.first().copied()))
            .unwrap_or(0.0);
        let mut matrix = DMatrix::<f64>::zeros(count, count);
        let mut rhs = DVector::<f64>::zeros(count);
        for (index, node) in self.nodes.iter().enumerate() {
            if let Some(temperature) = node.fixed_temperature {
                matrix[(index, index)] = 1.0;
                rhs[index] = temperature - reference;
            } else {
                matrix[(index, index)] = storage[index];
                rhs[index] = node.heat_input;
                if let Some((previous, _)) = step {
                    rhs[index] += storage[index] * (previous[index] - reference);
                }
            }
        }
        for link in &self.links {
            let (from, to) = (link.from.0, link.to.0);
            if self.nodes[to].fixed_temperature.is_none() {
                add_exchange(&mut matrix, to, from, link.coefficient);
            }
            if matches!(link.kind, LinkKind::Conductance)
                && self.nodes[from].fixed_temperature.is_none()
            {
                add_exchange(&mut matrix, from, to, link.coefficient);
            }
        }
        for row in 0..count {
            let diagonal = matrix[(row, row)];
            if !diagonal.is_finite() || diagonal <= 0.0 {
                return Err(ThermalError::InvalidSolution);
            }
            for column in 0..count {
                matrix[(row, column)] /= diagonal;
            }
            rhs[row] /= diagonal;
        }
        if rhs.iter().any(|value| !value.is_finite()) {
            return Err(ThermalError::InvalidSolution);
        }
        let offsets = matrix
            .lu()
            .solve(&rhs)
            .ok_or(ThermalError::InvalidSolution)?;
        let temperatures = offsets
            .iter()
            .zip(&self.nodes)
            .map(|(offset, node)| node.fixed_temperature.unwrap_or(offset + reference))
            .collect::<Vec<_>>();
        if temperatures
            .iter()
            .any(|value| !value.is_finite() || *value < 0.0)
        {
            return Err(ThermalError::InvalidSolution);
        }

        let mut boundary_heat_rates = self
            .nodes
            .iter()
            .map(|node| node.fixed_temperature.map(|_| -node.heat_input))
            .collect::<Vec<_>>();
        let mut link_heat_rates = Vec::with_capacity(self.links.len());
        for link in &self.links {
            let rate = link.coefficient * (offsets[link.from.0] - offsets[link.to.0]);
            link_heat_rates.push(rate);
            if matches!(link.kind, LinkKind::Conductance) {
                if let Some(boundary) = &mut boundary_heat_rates[link.from.0] {
                    *boundary += rate;
                }
            }
            if let Some(boundary) = &mut boundary_heat_rates[link.to.0] {
                *boundary -= rate;
            }
        }
        if link_heat_rates
            .iter()
            .chain(boundary_heat_rates.iter().flatten())
            .any(|rate| !rate.is_finite())
        {
            return Err(ThermalError::InvalidSolution);
        }

        Ok(ThermalSolution {
            temperatures,
            link_heat_rates,
            boundary_heat_rates,
        })
    }

    fn check_references(&self, storage: &[f64]) -> Result<(), ThermalError> {
        let mut downstream = vec![Vec::new(); self.nodes.len()];
        for link in &self.links {
            if link.coefficient == 0.0 {
                continue;
            }
            downstream[link.from.0].push(link.to.0);
            if matches!(link.kind, LinkKind::Conductance) {
                downstream[link.to.0].push(link.from.0);
            }
        }
        let mut anchored = vec![false; self.nodes.len()];
        let mut visit = Vec::new();
        for (index, node) in self.nodes.iter().enumerate() {
            if node.fixed_temperature.is_some() || storage[index] > 0.0 {
                anchored[index] = true;
                visit.push(index);
            }
        }
        while let Some(index) = visit.pop() {
            for &next in &downstream[index] {
                if !anchored[next] {
                    anchored[next] = true;
                    visit.push(next);
                }
            }
        }
        if let Some(index) = anchored.iter().position(|value| !value) {
            return Err(ThermalError::Unanchored(NodeId(index)));
        }
        Ok(())
    }
}

fn add_exchange(matrix: &mut DMatrix<f64>, target: usize, other: usize, coefficient: f64) {
    matrix[(target, target)] += coefficient;
    matrix[(target, other)] -= coefficient;
}
