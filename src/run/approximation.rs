//
// Project : QuYuan (曲院)
// File    : src/run/approximation.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the approximations of a run by name
//

//! The approximations of a run by the name of the `approximation` key,
//! with the access to their instantaneous part for the energy; every
//! approximation is boxed, so the two enumerations stay small. The
//! approximations whose constructors reject a model (a lattice with a
//! non-local `V` or the Kanamori lists in the momentum-space TOA and
//! FLEX; a bond between a
//! site-orbital and itself over `2 r = 0` in the momentum-space TPP and
//! TPH; a `V_ij` bond or a Kanamori vertex in the cluster `flex` and
//! `toa`) panic in their constructor, as in the library API; a
//! configuration file does not reach them: the configuration layer
//! reports these combinations first (`config::typed`), with a non-zero
//! `u` or `v` of `[holstein]` that Migdal would ignore; the channels
//! `gw`, `tpp` and
//! `tph` of the `[kanamori]` table are the approximations of
//! `docs/theory/kanamori.md`, section 6; `tph-full`, `toa` and `flex` of
//! that table are the approximations of
//! `docs/theory/kanamori-third-order.md`.

use kadanoffbaym::linalg::DenseMat;

use crate::model::{Cluster, Lattice};
use crate::run::RunError;
use crate::sigma::{
    Flex, GW, HartreeFock, KPointFlex, KPointGW, KPointHartreeFock, KPointSecondBorn, KPointTPH,
    KPointTPP, KPointToa, KanamoriFlex, KanamoriGW, KanamoriHartreeFock, KanamoriSecondBorn,
    KanamoriTPH, KanamoriTPHFull, KanamoriTPP, KanamoriToa, SecondBorn, SelfEnergy, TMatrixPH,
    TMatrixPP, Toa,
};

/// The approximation of a cluster or of a Kanamori cluster.
pub(super) enum ClusterApproximation {
    /// The Hartree-Fock theory (`hf`).
    HartreeFock(Box<HartreeFock>),

    /// The second Born approximation (`2b`).
    SecondBorn(Box<SecondBorn>),

    /// The GW approximation (`gw`).
    GW(Box<GW>),

    /// The T-matrix approximation in the particle-particle channel (`tpp`).
    TMatrixPP(Box<TMatrixPP>),

    /// The T-matrix approximation in the particle-hole channel (`tph`).
    TMatrixPH(Box<TMatrixPH>),

    /// The fluctuation-exchange approximation (`flex`).
    Flex(Box<Flex>),

    /// The third-order approximation (`toa`), `docs/theory/toa.md`.
    Toa(Box<Toa>),

    /// The Hartree-Fock theory of a Kanamori cluster (`hf`).
    KanamoriHartreeFock(Box<KanamoriHartreeFock>),

    /// The second Born approximation of a Kanamori cluster (`2b`).
    KanamoriSecondBorn(Box<KanamoriSecondBorn>),

    /// The GW approximation of the Kanamori vertex (`gw`).
    KanamoriGW(Box<KanamoriGW>),

    /// The T-matrix approximation of the Kanamori vertex in the
    /// particle-particle channel (`tpp`).
    KanamoriTPP(Box<KanamoriTPP>),

    /// The T-matrix approximation of the Kanamori vertex in the
    /// particle-hole channel (`tph`).
    KanamoriTPH(Box<KanamoriTPH>),

    /// The particle-hole ladder of the Kanamori vertex with the full
    /// antisymmetrized kernel (`tph-full`),
    /// `docs/theory/kanamori-third-order.md`.
    KanamoriTPHFull(Box<KanamoriTPHFull>),

    /// The third-order approximation of the Kanamori vertex (`toa`).
    KanamoriToa(Box<KanamoriToa>),

    /// The fluctuation-exchange approximation of the Kanamori vertex
    /// (`flex`).
    KanamoriFlex(Box<KanamoriFlex>),
}

impl ClusterApproximation {
    /// The approximation of `name` (the `approximation` key of the
    /// table) for `cluster` on a grid of `nt` steps of `hstep`;
    /// `kanamori` selects the names of the `[kanamori]` table.
    pub(super) fn new(
        kanamori: bool,
        name: &str,
        cluster: &Cluster,
        nt: i64,
        hstep: f64,
    ) -> Result<ClusterApproximation, RunError> {
        let approx = match (kanamori, name) {
            (false, "hf") => {
                ClusterApproximation::HartreeFock(Box::new(HartreeFock::new(cluster, nt)))
            }
            (false, "2b") => {
                ClusterApproximation::SecondBorn(Box::new(SecondBorn::new(cluster, nt, hstep)))
            }
            (false, "gw") => ClusterApproximation::GW(Box::new(GW::new(cluster, nt, hstep))),
            (false, "tpp") => {
                ClusterApproximation::TMatrixPP(Box::new(TMatrixPP::new(cluster, nt, hstep)))
            }
            (false, "tph") => {
                ClusterApproximation::TMatrixPH(Box::new(TMatrixPH::new(cluster, nt, hstep)))
            }
            (false, "flex") => ClusterApproximation::Flex(Box::new(Flex::new(cluster, nt, hstep))),
            (false, "toa") => ClusterApproximation::Toa(Box::new(Toa::new(cluster, nt, hstep))),
            (true, "hf") => ClusterApproximation::KanamoriHartreeFock(Box::new(
                KanamoriHartreeFock::new(cluster, nt, hstep),
            )),
            (true, "2b") => ClusterApproximation::KanamoriSecondBorn(Box::new(
                KanamoriSecondBorn::new(cluster, nt, hstep),
            )),
            (true, "gw") => {
                ClusterApproximation::KanamoriGW(Box::new(KanamoriGW::new(cluster, nt, hstep)))
            }
            (true, "tpp") => {
                ClusterApproximation::KanamoriTPP(Box::new(KanamoriTPP::new(cluster, nt, hstep)))
            }
            (true, "tph") => {
                ClusterApproximation::KanamoriTPH(Box::new(KanamoriTPH::new(cluster, nt, hstep)))
            }
            (true, "tph-full") => ClusterApproximation::KanamoriTPHFull(Box::new(
                KanamoriTPHFull::new(cluster, nt, hstep),
            )),
            (true, "toa") => {
                ClusterApproximation::KanamoriToa(Box::new(KanamoriToa::new(cluster, nt, hstep)))
            }
            (true, "flex") => {
                ClusterApproximation::KanamoriFlex(Box::new(KanamoriFlex::new(cluster, nt, hstep)))
            }
            _ => {
                return Err(RunError::Unsupported {
                    model: if kanamori {
                        "kanamori".to_string()
                    } else {
                        "cluster".to_string()
                    },
                    approximation: name.to_string(),
                });
            }
        };
        Ok(approx)
    }

    /// The self-energy object handed to the driver.
    pub(super) fn solver(&mut self) -> &mut dyn SelfEnergy {
        match self {
            ClusterApproximation::HartreeFock(a) => a.as_mut(),
            ClusterApproximation::SecondBorn(a) => a.as_mut(),
            ClusterApproximation::GW(a) => a.as_mut(),
            ClusterApproximation::TMatrixPP(a) => a.as_mut(),
            ClusterApproximation::TMatrixPH(a) => a.as_mut(),
            ClusterApproximation::Flex(a) => a.as_mut(),
            ClusterApproximation::Toa(a) => a.as_mut(),
            ClusterApproximation::KanamoriHartreeFock(a) => a.as_mut(),
            ClusterApproximation::KanamoriSecondBorn(a) => a.as_mut(),
            ClusterApproximation::KanamoriGW(a) => a.as_mut(),
            ClusterApproximation::KanamoriTPP(a) => a.as_mut(),
            ClusterApproximation::KanamoriTPH(a) => a.as_mut(),
            ClusterApproximation::KanamoriTPHFull(a) => a.as_mut(),
            ClusterApproximation::KanamoriToa(a) => a.as_mut(),
            ClusterApproximation::KanamoriFlex(a) => a.as_mut(),
        }
    }

    /// The self-energy object for the observables, after the solve: the
    /// auxiliary two-time blocks of the approximation.
    pub(super) fn reference(&self) -> &dyn SelfEnergy {
        match self {
            ClusterApproximation::HartreeFock(a) => a.as_ref(),
            ClusterApproximation::SecondBorn(a) => a.as_ref(),
            ClusterApproximation::GW(a) => a.as_ref(),
            ClusterApproximation::TMatrixPP(a) => a.as_ref(),
            ClusterApproximation::TMatrixPH(a) => a.as_ref(),
            ClusterApproximation::Flex(a) => a.as_ref(),
            ClusterApproximation::Toa(a) => a.as_ref(),
            ClusterApproximation::KanamoriHartreeFock(a) => a.as_ref(),
            ClusterApproximation::KanamoriSecondBorn(a) => a.as_ref(),
            ClusterApproximation::KanamoriGW(a) => a.as_ref(),
            ClusterApproximation::KanamoriTPP(a) => a.as_ref(),
            ClusterApproximation::KanamoriTPH(a) => a.as_ref(),
            ClusterApproximation::KanamoriTPHFull(a) => a.as_ref(),
            ClusterApproximation::KanamoriToa(a) => a.as_ref(),
            ClusterApproximation::KanamoriFlex(a) => a.as_ref(),
        }
    }

    /// The instantaneous self-energy `Sigma^HF` of the step `tstp` of the
    /// latest evaluation.
    pub(super) fn sigma_at(&self, tstp: i64) -> &DenseMat {
        match self {
            ClusterApproximation::HartreeFock(a) => a.sigma_at(tstp),
            ClusterApproximation::SecondBorn(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::GW(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::TMatrixPP(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::TMatrixPH(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::Flex(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::Toa(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::KanamoriHartreeFock(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::KanamoriSecondBorn(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::KanamoriGW(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::KanamoriTPP(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::KanamoriTPH(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::KanamoriTPHFull(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::KanamoriToa(a) => a.sigma_hartree_at(tstp),
            ClusterApproximation::KanamoriFlex(a) => a.sigma_hartree_at(tstp),
        }
    }
}

/// The approximation of a lattice in momentum space.
pub(super) enum LatticeApproximation {
    /// The Hartree-Fock theory (`hf`).
    HartreeFock(Box<KPointHartreeFock>),

    /// The second Born approximation (`2b`).
    SecondBorn(Box<KPointSecondBorn>),

    /// The GW approximation (`gw`).
    GW(Box<KPointGW>),

    /// The T-matrix approximation in the particle-particle channel (`tpp`).
    TMatrixPP(Box<KPointTPP>),

    /// The T-matrix approximation in the particle-hole channel (`tph`).
    TMatrixPH(Box<KPointTPH>),

    /// The third-order approximation (`toa`), `docs/theory/toa.md`,
    /// section 7.
    Toa(Box<KPointToa>),

    /// The fluctuation-exchange approximation (`flex`),
    /// `docs/theory/flex.md`, section 8.
    Flex(Box<KPointFlex>),
}

impl LatticeApproximation {
    /// The approximation of `name` for `lattice` on a grid of `nt` steps
    /// of `hstep`. The run solves from the thermal state of the lattice,
    /// symmetric in the two spins without a Zeeman field: `tph` is built
    /// for such a run (`KPointTPH::new_spin_symmetric`), its pair basis
    /// folded without a field (`docs/theory/kpoint-kanamori.md`, section
    /// 13).
    pub(super) fn new(
        name: &str,
        lattice: &Lattice,
        nt: i64,
        hstep: f64,
    ) -> Result<LatticeApproximation, RunError> {
        let approx = match name {
            "hf" => {
                LatticeApproximation::HartreeFock(Box::new(KPointHartreeFock::new(lattice, nt)))
            }
            "2b" => LatticeApproximation::SecondBorn(Box::new(KPointSecondBorn::new(
                lattice, nt, hstep,
            ))),
            "gw" => LatticeApproximation::GW(Box::new(KPointGW::new(lattice, nt, hstep))),
            "tpp" => LatticeApproximation::TMatrixPP(Box::new(KPointTPP::new(lattice, nt, hstep))),
            "tph" => LatticeApproximation::TMatrixPH(Box::new(KPointTPH::new_spin_symmetric(
                lattice, nt, hstep,
            ))),
            "toa" => LatticeApproximation::Toa(Box::new(KPointToa::new(lattice, nt, hstep))),
            "flex" => LatticeApproximation::Flex(Box::new(KPointFlex::new(lattice, nt, hstep))),
            _ => {
                return Err(RunError::Unsupported {
                    model: "lattice".to_string(),
                    approximation: name.to_string(),
                });
            }
        };
        Ok(approx)
    }

    /// The self-energy object handed to the driver.
    pub(super) fn solver(&mut self) -> &mut dyn SelfEnergy {
        match self {
            LatticeApproximation::HartreeFock(a) => a.as_mut(),
            LatticeApproximation::SecondBorn(a) => a.as_mut(),
            LatticeApproximation::GW(a) => a.as_mut(),
            LatticeApproximation::TMatrixPP(a) => a.as_mut(),
            LatticeApproximation::TMatrixPH(a) => a.as_mut(),
            LatticeApproximation::Toa(a) => a.as_mut(),
            LatticeApproximation::Flex(a) => a.as_mut(),
        }
    }

    /// The self-energy object for the observables, after the solve: the
    /// auxiliary two-time blocks of the approximation.
    pub(super) fn reference(&self) -> &dyn SelfEnergy {
        match self {
            LatticeApproximation::HartreeFock(a) => a.as_ref(),
            LatticeApproximation::SecondBorn(a) => a.as_ref(),
            LatticeApproximation::GW(a) => a.as_ref(),
            LatticeApproximation::TMatrixPP(a) => a.as_ref(),
            LatticeApproximation::TMatrixPH(a) => a.as_ref(),
            LatticeApproximation::Toa(a) => a.as_ref(),
            LatticeApproximation::Flex(a) => a.as_ref(),
        }
    }

    /// The instantaneous self-energy `Sigma^HF` of the k point `k`, the
    /// spin block `spin` and the step `tstp` of the latest evaluation.
    pub(super) fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        match self {
            LatticeApproximation::HartreeFock(a) => a.sigma_at(tstp, k, spin),
            LatticeApproximation::SecondBorn(a) => a.sigma_at(tstp, k, spin),
            LatticeApproximation::GW(a) => a.sigma_at(tstp, k, spin),
            LatticeApproximation::TMatrixPP(a) => a.sigma_at(tstp, k, spin),
            LatticeApproximation::TMatrixPH(a) => a.sigma_at(tstp, k, spin),
            LatticeApproximation::Toa(a) => a.sigma_at(tstp, k, spin),
            LatticeApproximation::Flex(a) => a.sigma_at(tstp, k, spin),
        }
    }
}
