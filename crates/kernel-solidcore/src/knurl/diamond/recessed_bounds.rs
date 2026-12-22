// SPDX-License-Identifier: Apache-2.0
//! Native face support for a Recessed Diamond with a clipped end.

use cad_geom::knurl::diamond::support::EndSupport;
use solidcraft_geom::Aabb3;
use super::recessed_assembly::{DirectBand, FaceRole};
use super::{Result, check_cancelled, invalid};

pub(super) fn bounds(candidate: &DirectBand, support: EndSupport) -> Result<Aabb3> {
    check_cancelled()?;
    let selected = candidate.faces.iter().enumerate().filter_map(|(index, role)| {
        let present = match role {
            FaceRole::StockCap { .. } => true,
            FaceRole::Profile { row, .. } => support.needs_row(*row),
            FaceRole::StockWall => false,
        };
        present.then_some((index, false))
    }).collect::<Vec<_>>();
    let body = &candidate.body;
    let trimmed = crate::surfaces::taken(body, body.record(), &selected)?;
    if trimmed.face_count() != selected.len() {
        return Err(invalid("The Recessed Diamond bounds check could not preserve the original end surfaces."));
    }
    let measured = trimmed.exact_bounds()?;
    check_cancelled()?;
    let [min, max] = support.certify([measured.min, measured.max])
        .ok_or_else(|| invalid("The clipped ends of this Recessed Diamond cannot be certified at this orientation. Leave a collar at each end or change the band length."))?;
    Ok(Aabb3 { min, max })
}
