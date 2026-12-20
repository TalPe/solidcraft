//! Pattern identities for the native Knurl feature.

use serde::{Deserialize, Serialize};

// Each entry defines the native spelling, display order and availability.
macro_rules! knurl_patterns {
    ($( $(#[$attr:meta])* $pattern:ident => ($id:literal, $available:literal) ),+ $(,)?) => {
        /// The arrangement of grooves on the selected cylindrical face.
        #[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, solidcraft_derive::Walk)]
        pub enum KnurlPattern {
            $(
                $(#[$attr])*
                #[serde(rename = $id)]
                $pattern,
            )+
        }

        impl KnurlPattern {
            /// Implemented and planned patterns, in presentation order.
            pub const ALL: [Self; 7] = [$(Self::$pattern),+];

            /// The stable identifier used by commands and native designs.
            pub const fn id(self) -> &'static str {
                match self { $(Self::$pattern => $id),+ }
            }

            /// Match a stable identifier, including those for planned patterns.
            pub fn from_id(id: &str) -> Option<Self> {
                match id { $($id => Some(Self::$pattern),)+ _ => None }
            }

            /// Whether this version can produce geometry for the pattern.
            pub const fn is_available(self) -> bool {
                match self { $(Self::$pattern => $available),+ }
            }

            /// The message ID for the pattern's display name.
            pub const fn label_key(self) -> &'static str {
                match self { $(Self::$pattern => concat!("knurl.pattern.", $id)),+ }
            }

            /// The message ID for the reason a planned pattern is disabled.
            pub const fn unavailable_label_key(self) -> Option<&'static str> {
                if self.is_available() { None } else { Some("knurl.pattern_not_implemented") }
            }
        }
    };
}

impl KnurlPattern {
    /// Pattern used by SolidCore's mathematical planner.
    pub const fn mathematical(self) -> cad_geom::knurl::Pattern {
        use cad_geom::knurl::Pattern;
        match self {
            Self::Straight => Pattern::Straight,
            Self::DiagonalLeft => Pattern::DiagonalLeft,
            Self::DiagonalRight => Pattern::DiagonalRight,
            Self::DiamondRaised => Pattern::DiamondRaised,
            Self::DiamondRecessed => Pattern::DiamondRecessed,
            Self::CrossRaised => Pattern::CrossRaised,
            Self::CrossRecessed => Pattern::CrossRecessed,
        }
    }

    /// Whether the pattern has an angle to the cylinder axis.
    pub const fn uses_helix(self) -> bool {
        matches!(self, Self::DiagonalLeft | Self::DiagonalRight | Self::DiamondRaised | Self::DiamondRecessed)
    }
}

knurl_patterns! {
    /// Straight V-grooves running along the cylinder axis.
    #[default]
    Straight => ("straight", true),
    DiagonalLeft => ("diagonal_left", true),
    DiagonalRight => ("diagonal_right", true),
    DiamondRaised => ("diamond_raised", true),
    DiamondRecessed => ("diamond_recessed", true),
    CrossRaised => ("cross_raised", true),
    CrossRecessed => ("cross_recessed", true),
}

/// A Knurl either changes the solid or adds a display-only marking.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, solidcraft_derive::Walk)]
#[serde(rename_all = "snake_case")]
pub enum KnurlRepresentation {
    /// A solid with material removed.
    #[default]
    Modeled,
    /// Display-only strokes on the original solid.
    Cosmetic,
}

impl KnurlRepresentation {
    /// Whether this is the default for designs written before cosmetic Knurl.
    pub fn is_modeled(&self) -> bool {
        *self == Self::Modeled
    }
}
