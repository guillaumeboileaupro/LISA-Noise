// SPDX-License-Identifier: GPL-3.0-only
//! SCI and REF upper clock sidebands added to the split carrier graph.
//!
//! The first 39 primitives and 18 rows are exactly those of `carrier`.
//! Each sideband beam is its carrier plus m (q + M): m is the modulation
//! frequency over the nominal optical frequency, q the clock rate noise of
//! the emitting spacecraft and M the modulation noise of the emitting MOSA.
//! No TMI sideband, filtering, electronic delay or clock correction here.
use crate::{Error,carrier::{self,Term,ADJACENT,CARRIERS,HOST,REVERSE}};

pub const PRIMITIVES:usize=carrier::PRIMITIVES+18;
pub const MEASUREMENTS:usize=CARRIERS+12;
pub const SCI_SB:usize=CARRIERS;
pub const REF_SB:usize=CARRIERS+6;
const MODULATION:usize=carrier::PRIMITIVES;
const OMS_SCI_SB:usize=MODULATION+6;
const OMS_REF_SB:usize=MODULATION+12;
const CLOCK:usize=36;
const BACKLINK:usize=12;

pub const ADDED_DRIVER_LABELS:[&str;18]=[
    "modulation_12","modulation_21","modulation_13","modulation_31","modulation_23","modulation_32",
    "oms_sci_sb_12","oms_sci_sb_21","oms_sci_sb_13","oms_sci_sb_31","oms_sci_sb_23","oms_sci_sb_32",
    "oms_ref_sb_12","oms_ref_sb_21","oms_ref_sb_13","oms_ref_sb_31","oms_ref_sb_23","oms_ref_sb_32",
];
pub const ADDED_MEASUREMENT_LABELS:[&str;12]=[
    "sci_sb_12","sci_sb_21","sci_sb_13","sci_sb_31","sci_sb_23","sci_sb_32",
    "ref_sb_12","ref_sb_21","ref_sb_13","ref_sb_31","ref_sb_23","ref_sb_32",
];

pub fn driver_labels()->Vec<&'static str>{
    carrier::DRIVER_LABELS.into_iter().chain(ADDED_DRIVER_LABELS).collect()
}
pub fn measurement_labels()->Vec<&'static str>{
    carrier::CARRIER_LABELS.into_iter().chain(ADDED_MEASUREMENT_LABELS).collect()
}

/// Fixed-calibration sparse graph. gains are the signed total beatnote
/// offsets of every row, carrier or sideband, over the nominal optical
/// frequency and (1 + nominal local clock rate). modulation[i] is the
/// positive modulation frequency of MOSA i over the same optical frequency.
/// Terms with a reception describe the distant beam at its emission: the
/// geometry layer applies one differentiated delay to all of them.
pub fn terms(gains:&[f64;MEASUREMENTS],optical:&[f64;6],modulation:&[f64;6])->Result<Vec<Term>,Error>{
    if gains.iter().any(|v|!v.is_finite()) || modulation.iter().any(|v|!v.is_finite()||*v<=0.){
        return Err(Error::InvalidInput);
    }
    let base:[f64;CARRIERS]=std::array::from_fn(|i|gains[i]);
    let mut out=carrier::carrier_terms(&base,optical)?;
    out.try_reserve_exact(102).map_err(|_|Error::Allocation)?;
    for i in 0..6{
        // Beam emitted by a MOSA: laser + m (clock + modulation noise).
        let beam=|out:&mut Vec<Term>,measurement:usize,mosa:usize,reception:Option<usize>,sign:f64|{
            for (primitive,c) in [(mosa,1.),(CLOCK+HOST[mosa],modulation[mosa]),(MODULATION+mosa,modulation[mosa])]{
                out.push(Term{measurement,primitive,reception,coefficient:sign*c});
            }
        };
        let (sci,reference)=(SCI_SB+i,REF_SB+i);
        beam(&mut out,sci,REVERSE[i],Some(i),1.);
        beam(&mut out,sci,i,None,-1.);
        beam(&mut out,reference,ADJACENT[i],None,1.);
        beam(&mut out,reference,i,None,-1.);
        for (measurement,primitive,coefficient) in [
            (sci,OMS_SCI_SB+i,1.),(sci,CLOCK+HOST[i],-gains[sci]),
            (reference,BACKLINK+i,1.),(reference,OMS_REF_SB+i,1.),
            (reference,CLOCK+HOST[i],-gains[reference])]{
            out.push(Term{measurement,primitive,reception:None,coefficient});
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests{
    use super::*;
    #[test]
    fn carrier_prefix_and_beam_signs(){
        let gains:[f64;MEASUREMENTS]=std::array::from_fn(|i|0.01*(i as f64-11.));
        let m=[0.5,0.6,0.7,0.8,0.9,1.];
        let t=terms(&gains,&[1.;6],&m).unwrap();
        let base:[f64;CARRIERS]=std::array::from_fn(|i|gains[i]);
        assert_eq!(&t[..90],&carrier::carrier_terms(&base,&[1.;6]).unwrap()[..]);
        assert_eq!(t.len(),192);
        // SCI_SB_12 receives the MOSA 21 beam emitted by spacecraft 2.
        for (p,c) in [(1,1.),(37,0.6),(40,0.6)]{
            assert!(t.contains(&Term{measurement:18,primitive:p,reception:Some(0),coefficient:c}));
        }
        // REF_SB_12 compares MOSA 13 with 12: common clock leaves m13-m12.
        let clock:f64=t.iter().filter(|x|x.measurement==24&&x.primitive==36).map(|x|x.coefficient).sum();
        assert!((clock-(0.7-0.5-gains[24])).abs()<1e-15);
        assert!(terms(&gains,&[1.;6],&[0.;6]).is_err());
        assert!(terms(&[f64::NAN;MEASUREMENTS],&[1.;6],&m).is_err());
    }
}
