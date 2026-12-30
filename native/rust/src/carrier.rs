// SPDX-License-Identifier: GPL-3.0-only
//! Split DDPC receiver-first carrier measurement topology.
//!
//! Inputs are signed fractional-frequency perturbations. Geometry supplies
//! already differentiated and retarded distant laser values; no delay,
//! filtering, locking, clock synchronization or ranging model lives here.
use crate::Error;

pub const MOSAS: [&str;6] = ["12","21","13","31","23","32"];
pub const PRIMITIVES: usize = 39;
pub const CARRIERS: usize = 18;
pub const REVERSE: [usize;6] = [1,0,3,2,5,4];
pub const ADJACENT: [usize;6] = [2,4,0,5,1,3];
pub(crate) const HOST: [usize;6] = [0,1,0,2,1,2];

pub const DRIVER_LABELS: [&str;PRIMITIVES] = [
    "laser_12","laser_21","laser_13","laser_31","laser_23","laser_32",
    "tm_12","tm_21","tm_13","tm_31","tm_23","tm_32",
    "backlink_12","backlink_21","backlink_13","backlink_31","backlink_23","backlink_32",
    "oms_sci_12","oms_sci_21","oms_sci_13","oms_sci_31","oms_sci_23","oms_sci_32",
    "oms_ref_12","oms_ref_21","oms_ref_13","oms_ref_31","oms_ref_23","oms_ref_32",
    "oms_tmi_12","oms_tmi_21","oms_tmi_13","oms_tmi_31","oms_tmi_23","oms_tmi_32",
    "clock_1","clock_2","clock_3",
];
pub const CARRIER_LABELS: [&str;CARRIERS] = [
    "sci_12","sci_21","sci_13","sci_31","sci_23","sci_32",
    "ref_12","ref_21","ref_13","ref_31","ref_23","ref_32",
    "tmi_12","tmi_21","tmi_13","tmi_31","tmi_23","tmi_32",
];

/// A local or externally propagated primitive coefficient. A reception
/// index is present only for the distant laser, whose primitive identity
/// is the remote MOSA. A caller propagating spectral modes must retain
/// their common latent phase, rather than redraw it independently.
#[derive(Clone,Copy,Debug,PartialEq)]
pub struct Term{
    pub measurement:usize,
    pub primitive:usize,
    pub reception:Option<usize>,
    pub coefficient:f64,
}

fn visit(gains:&[f64;CARRIERS],optical:&[f64;6],mut emit:impl FnMut(Term)){
    for i in 0..6{
        let mut term=|measurement,primitive,reception,coefficient|
            emit(Term{measurement,primitive,reception,coefficient});
        // SCI: distant minus local; readout and receiving clock.
        term(i,REVERSE[i],Some(i),1.);
        term(i,i,None,-1.);
        term(i,18+i,None,1.);
        term(i,36+HOST[i],None,-gains[i]);
        // REF and TMI: adjacent minus local; same effective backlink.
        for (row,oms) in [(6+i,24+i),(12+i,30+i)]{
            term(row,ADJACENT[i],None,1.);
            term(row,i,None,-1.);
            term(row,12+i,None,1.);
            term(row,oms,None,1.);
            term(row,36+HOST[i],None,-gains[row]);
        }
        // Positive TM velocity toward local bench increases local beam
        // frequency on its round trip; beatnote subtracts that beam.
        term(12+i,6+i,None,-2.*optical[i]);
    }
}

/// Each gain is the signed carrier beatnote offset / nominal optical
/// frequency / (1 + nominal local clock rate). The caller can supply
/// different calibration at every reception. Zero disables clock coupling.
/// optical[i] is the local mean carrier frequency divided by the common
/// nominal optical frequency. The reduced limit sets all ratios to one.
pub fn carrier_terms(gains:&[f64;CARRIERS],optical:&[f64;6])->Result<Vec<Term>,Error>{
    if gains.iter().any(|v|!v.is_finite()) || optical.iter().any(|v|!v.is_finite()||*v<=0.){
        return Err(Error::InvalidInput);
    }
    let mut terms=Vec::new();
    terms.try_reserve_exact(90).map_err(|_|Error::Allocation)?;
    visit(gains,optical,|term|terms.push(term));
    Ok(terms)
}

fn mul(a:usize,b:usize)->Result<usize,Error>{a.checked_mul(b).ok_or(Error::Allocation)}

/// Input rows share the reception time. incoming[i] is the differentiated
/// delayed laser of REVERSE[i] at reception MOSA i, in the same normalization.
pub fn compose(local:&[[f64;PRIMITIVES]],incoming:&[[f64;6]],
    gains:&[[f64;CARRIERS]],optical:&[[f64;6]],max_working_bytes:usize)->Result<Vec<[f64;CARRIERS]>,Error>{
    if local.is_empty() || incoming.len()!=local.len() || gains.len()!=local.len() || optical.len()!=local.len()
        || local.iter().flatten().chain(incoming.iter().flatten())
            .chain(gains.iter().flatten()).any(|x|!x.is_finite())
        || optical.iter().flatten().any(|v|!v.is_finite()||*v<=0.){
        return Err(Error::InvalidInput);
    }
    let bytes=mul(mul(local.len(),CARRIERS)?,8)?;
    if bytes>max_working_bytes{return Err(Error::Allocation);}
    let mut output=Vec::new();
    output.try_reserve_exact(local.len()).map_err(|_|Error::Allocation)?;
    for (((x,y),g),o) in local.iter().zip(incoming).zip(gains).zip(optical){
        let mut row=[0.;CARRIERS];
        visit(g,o,|t|row[t.measurement]+=t.coefficient*match t.reception{
            Some(i)=>y[i],None=>x[t.primitive],
        });
        if row.iter().any(|v|!v.is_finite()){return Err(Error::NonFinite);}
        output.push(row);
    }
    Ok(output)
}

/// Complex factor projection for a *fixed* calibration on supplied nodes.
/// Input (node, primitive, mode, real/imag) and (node, reception, mode, real/imag)
/// use the same common independent-mode columns. The distant input is the
/// already propagated laser factor, not a second independent realization.
/// Output (node, carrier, mode, real/imag) is a factor, not a PSD.
pub fn project_factors(local:&[f64],incoming:&[f64],nodes:usize,rank:usize,
    gains:&[f64;CARRIERS],optical:&[f64;6],max_working_bytes:usize,max_terms:usize)->Result<Vec<f64>,Error>{
    if nodes==0 || rank==0{return Err(Error::InvalidInput);}
    let stride=mul(rank,2)?;
    if local.len()!=mul(mul(nodes,PRIMITIVES)?,stride)?
        || incoming.len()!=mul(mul(nodes,6)?,stride)?
        || local.iter().chain(incoming.iter()).any(|v|!v.is_finite()){
        return Err(Error::InvalidInput);
    }
    let len=mul(mul(nodes,CARRIERS)?,stride)?;
    let bytes=mul(len,8)?.checked_add(mul(90,std::mem::size_of::<Term>())?).ok_or(Error::Allocation)?;
    if bytes>max_working_bytes{return Err(Error::Allocation);}
    if mul(mul(nodes,stride)?,90)?>max_terms{return Err(Error::InvalidInput);}
    let terms=carrier_terms(gains,optical)?;
    let mut output=Vec::new();
    output.try_reserve_exact(len).map_err(|_|Error::Allocation)?;
    output.resize(len,0.);
    for n in 0..nodes{
        for t in &terms{
            let (src,start)=match t.reception{
                Some(i)=>(incoming,(n*6+i)*stride),
                None=>(local,(n*PRIMITIVES+t.primitive)*stride),
            };
            let dst=(n*CARRIERS+t.measurement)*stride;
            for k in 0..stride{output[dst+k]+=t.coefficient*src[start+k];}
        }
    }
    if output.iter().any(|v|!v.is_finite()){return Err(Error::NonFinite);}
    Ok(output)
}

#[cfg(test)]
mod tests{
    use super::*;
    #[test]
    fn carrier_signs_and_mosa_identity(){
        let mut x=[0.;PRIMITIVES];let mut y=[0.;6];let mut g=[0.;CARRIERS];
        x[0]=1.;x[2]=3.;x[6]=0.5;x[12]=2.;x[18]=0.25;x[24]=0.75;
        x[30]=1.25;x[36]=0.2;y[0]=4.;g[0]=0.5;g[6]=-0.5;g[12]=-0.5;
        let got=compose(&[x],&[y],&[g],&[[1.;6]],1024).unwrap()[0];
        assert!((got[0]-3.15).abs()<1e-14);
        assert!((got[6]-4.85).abs()<1e-14);
        assert!((got[12]-4.35).abs()<1e-14);
        let terms=carrier_terms(&g,&[1.;6]).unwrap();
        assert_eq!(terms.iter().filter(|t|t.reception.is_some()).count(),6);
        for i in 0..6{
            assert!(terms.contains(&Term{measurement:i,primitive:REVERSE[i],
                reception:Some(i),coefficient:1.}));
        }
        assert_eq!(compose(&[x],&[y],&[g],&[[1.;6]],1),Err(Error::Allocation));
    }
    #[test]
    fn factor_columns_preserve_complex_quadratures(){
        let mut x=vec![0.;PRIMITIVES*4];
        let mut y=vec![0.;6*4];
        x[0]=1.;x[1]=2.;y[0]=3.;y[1]=-4.;x[2]=0.5;x[3]=0.7;
        let out=project_factors(&x,&y,1,2,&[0.;CARRIERS],&[1.;6],8192,10000).unwrap();
        assert_eq!(&out[..4],&[2.,-6.,-0.5,-0.7]);
        assert!(project_factors(&x,&y,1,0,&[0.;CARRIERS],&[1.;6],8192,10000).is_err());
        assert_eq!(project_factors(&x,&y,1,2,&[0.;CARRIERS],&[1.;6],1,10000),Err(Error::Allocation));
        assert!(project_factors(&x,&y,1,2,&[0.;CARRIERS],&[1.;6],8192,1).is_err());
    }
}
