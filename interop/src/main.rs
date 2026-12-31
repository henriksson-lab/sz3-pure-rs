use sz3_pure_rs::*;use std::{fs,collections::BTreeMap,io::Write};
fn main(){let mut t:BTreeMap<(String,usize),BTreeMap<String,usize>>=BTreeMap::new();
for l in fs::read_to_string("man.tsv").unwrap().lines(){let f:Vec<_>=l.split('\t').collect();let d:Vec<usize>=f[2].split(',').map(|x|x.parse().unwrap()).collect();
let ty=if f[1]=="f32"{ScalarType::F32}else{ScalarType::F64};let z=fs::read(format!("{}.sz",f[0])).unwrap();let want=fs::read(format!("{}.dec",f[0])).unwrap();
let r=std::panic::catch_unwind(||Layout::new(&d,ty).unwrap().decompress(&z));
let s=match r{Err(_)=>"PANIC".into(),Ok(Ok(o))=>if o==want{"identical".into()}else{"WRONG OUTPUT".to_string()},Ok(Err(e))=>format!("err: {e}")};
*t.entry((f[4].into(),d.len())).or_default().entry(s).or_default()+=1;}
let bad=t.values().any(|v|v.contains_key("PANIC")||v.contains_key("WRONG OUTPUT"));
for(k,v)in t{println!("{:26} {}D {:?}",k.0,k.1,v);}
let mut m=fs::File::create("rev.tsv").unwrap();let mut id=0;
for d in [vec![3000],vec![61,47],vec![23,31,29],vec![7,9,13,11]]{for (tn,ty) in [("f32",ScalarType::F32),("f64",ScalarType::F64)]{let l=Layout::new(&d,ty).unwrap();
let mut b=vec![];for i in 0..l.count(){let v=(i as f64*0.01).sin()+((i*7919)%101) as f64*1e-3;if tn=="f32"{b.extend((v as f32).to_le_bytes())}else{b.extend(v.to_le_bytes())}}
let p=format!("data/r{id}");id+=1;fs::write(format!("{p}.raw"),&b).unwrap();fs::write(format!("{p}.rsz"),l.compress(&b,Sz3Mode::Absolute(1e-3)).unwrap()).unwrap();writeln!(m,"{p}\t{tn}\t0.001").unwrap();}}
if bad{std::process::exit(1)}}
