//
// Project : QuYuan (曲院)
// File    : src/sigma/auxiliary.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the auxiliary two-time blocks of the approximations
//

//! The auxiliary two-time blocks an approximation keeps after its
//! entries (V6e of the v4 plan): the solution `chi` of its ladder or GW
//! equation (the polarization of Migdal, the truncated ladder of TOA)
//! and the screened interaction it stores, per channel and per block.
//! [`SelfEnergy::auxiliaries`] hands them out and the observable
//! `two_particle` writes the Wigner transform of their retarded
//! component (`docs/acceptance/v4-contracts.md`, section 5).

use kadanoffbaym::types::ContourGreen;

/// The quantity of an auxiliary block.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AuxQuantity {
    /// `chi`: the solution of the ladder or GW equation, the
    /// polarization of Migdal, the truncated ladder `T = Q - Q V Q` of
    /// TOA.
    Chi,

    /// `screened`: the dynamic screened interaction the approximation
    /// keeps, `V chi V` or the synthesized `W` of a lattice, without the
    /// instantaneous bare vertex.
    Screened,
}

impl AuxQuantity {
    /// Every quantity, in the order of the contract.
    pub const ALL: [AuxQuantity; 2] = [AuxQuantity::Chi, AuxQuantity::Screened];

    /// Name in the configuration file.
    pub fn name(self) -> &'static str {
        match self {
            AuxQuantity::Chi => "chi",
            AuxQuantity::Screened => "screened",
        }
    }

    /// The quantity of this name, if any.
    pub fn from_name(name: &str) -> Option<AuxQuantity> {
        AuxQuantity::ALL.into_iter().find(|q| q.name() == name)
    }

    /// The code of the `quantity` column of `two_particle.txt`.
    pub fn code(self) -> f64 {
        match self {
            AuxQuantity::Chi => 0.0,
            AuxQuantity::Screened => 1.0,
        }
    }
}

/// The channel of an auxiliary block of the electrons.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AuxChannel {
    /// `gw`: the density channel of a cluster (a Kanamori vertex
    /// included), and the synthesized screened interaction of a lattice.
    Gw,

    /// `pp`: the particle-particle ladder.
    Pair,

    /// `ph`: the particle-hole ladder.
    Hole,

    /// `charge`: the spin-summed susceptibility of a lattice.
    Charge,

    /// `spin`: the spin-difference susceptibility of a lattice.
    Spin,
}

impl AuxChannel {
    /// Every channel, in the order of the contract.
    pub const ALL: [AuxChannel; 5] = [
        AuxChannel::Gw,
        AuxChannel::Pair,
        AuxChannel::Hole,
        AuxChannel::Charge,
        AuxChannel::Spin,
    ];

    /// Name in the configuration file.
    pub fn name(self) -> &'static str {
        match self {
            AuxChannel::Gw => "gw",
            AuxChannel::Pair => "pp",
            AuxChannel::Hole => "ph",
            AuxChannel::Charge => "charge",
            AuxChannel::Spin => "spin",
        }
    }

    /// The channel of this name, if any.
    pub fn from_name(name: &str) -> Option<AuxChannel> {
        AuxChannel::ALL.into_iter().find(|c| c.name() == name)
    }

    /// The code of the `channel` column of `two_particle.txt`.
    pub fn code(self) -> f64 {
        match self {
            AuxChannel::Gw => 0.0,
            AuxChannel::Pair => 1.0,
            AuxChannel::Hole => 2.0,
            AuxChannel::Charge => 3.0,
            AuxChannel::Spin => 4.0,
        }
    }
}

/// The basis of the indices of an auxiliary block.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum AuxBasis {
    /// The spin-orbitals `a = 2 i + sigma` of a cluster.
    SpinOrbital,

    /// The site-orbitals of the cell.
    SiteOrbital,

    /// The pairs of a pair basis, one label per index of the block:
    /// `(a, b)` for the two spin-orbitals of a pair of a cluster;
    /// `(a, s; b, t; r)` for a pair type of a lattice, the site-orbital
    /// `a` with the spin `s` in the cell `X` and the site-orbital `b`
    /// with the spin `t` in the cell `X + r`.
    Pairs(Vec<String>),

    /// A scalar: a phonon mode.
    Scalar,
}

/// An auxiliary two-time block an approximation keeps.
pub struct Auxiliary<'a> {
    /// The quantity of the block.
    pub quantity: AuxQuantity,

    /// The channel of the electrons; `None` for a phonon mode.
    pub channel: Option<AuxChannel>,

    /// The q point of a lattice; `None` for a cluster.
    pub q: Option<usize>,

    /// The spin block of a `(q, spin)` block; `None` when the block does
    /// not depend on the spin.
    pub spin: Option<usize>,

    /// The basis of the indices of the block.
    pub basis: AuxBasis,

    /// The block.
    pub green: &'a ContourGreen,
}

impl<'a> Auxiliary<'a> {
    /// An auxiliary block.
    pub fn new(
        quantity: AuxQuantity,
        channel: Option<AuxChannel>,
        q: Option<usize>,
        spin: Option<usize>,
        basis: AuxBasis,
        green: &'a ContourGreen,
    ) -> Auxiliary<'a> {
        Auxiliary {
            quantity,
            channel,
            q,
            spin,
            basis,
            green,
        }
    }
}

/// The two blocks of a channel of the electrons: `chi` (`solution`) and
/// `screened`, of the q point `q` (`None` for a cluster) and the spin
/// block `spin` (`None` without a spin dependence), on `basis`.
pub fn channel_pair<'a>(
    channel: AuxChannel,
    q: Option<usize>,
    spin: Option<usize>,
    basis: AuxBasis,
    solution: &'a ContourGreen,
    screened: &'a ContourGreen,
) -> [Auxiliary<'a>; 2] {
    [
        Auxiliary::new(
            AuxQuantity::Chi,
            Some(channel),
            q,
            spin,
            basis.clone(),
            solution,
        ),
        Auxiliary::new(
            AuxQuantity::Screened,
            Some(channel),
            q,
            spin,
            basis,
            screened,
        ),
    ]
}
