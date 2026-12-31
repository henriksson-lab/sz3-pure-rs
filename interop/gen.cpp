#include <fstream>
#include <random>
#include <cstring>
#include <string>
#include "SZ3/api/sz.hpp"
using namespace std;
template<class T> void wr(string p,const T*d,size_t n){ofstream(p,ios::binary).write((const char*)d,n*sizeof(T));}
template<class T> vector<T> field(vector<size_t> d,int kind){size_t n=1;for(auto x:d)n*=x;vector<T>v(n);mt19937 g(7);normal_distribution<double>q(0,1);
 for(size_t i=0;i<n;i++){size_t r=i;double s=0,l=0;for(int k=d.size()-1;k>=0;k--){double c=r%d[k];r/=d[k];s+=sin(c*0.13*(k+1));l+=c*(k+1)*0.37;}
  v[i]=kind==0?s:kind==1?s+0.2*q(g):l+0.03*q(g);}return v;}
template<class T> void go(ofstream&m,const char*ty){
 vector<vector<size_t>> ds={{3000},{61,47},{23,31,29},{7,9,13,11}};
 struct C{const char*name;int algo;int l,l2,r,r2;int interp;int dir;int bins;int omp;int blk;};
 vector<C> cs={{"default",1,1,0,1,0,1,0,65536,0,0},{"interp_linear",2,1,0,1,0,0,0,65536,0,0},{"interp_cubic",2,1,0,1,0,1,0,65536,0,0},
 {"interp_cubic_lastdir",2,1,0,1,0,1,-1,65536,0,0},{"interp_bins256",2,1,0,1,0,1,0,256,0,0},{"interp_blk16",2,1,0,1,0,1,0,65536,0,16},
 {"lorenzo1",0,1,0,0,0,1,0,65536,0,0},{"lorenzo2",0,0,1,0,0,1,0,65536,0,0},{"lorenzo1+2",0,1,1,0,0,1,0,65536,0,0},
 {"lorenzo+reg(default LR)",0,1,0,1,0,1,0,65536,0,0},{"reg1",0,0,0,1,0,1,0,65536,0,0},{"reg2",0,0,0,0,1,1,0,65536,0,0},{"lorenzo+reg2",0,1,0,0,1,1,0,65536,0,0},
 {"openmp",1,1,0,1,0,1,0,65536,1,0}};
 int id=0;
 for(auto&d:ds)for(int kind=0;kind<3;kind++)for(auto&c:cs){
  if(d.size()==4&&c.r2)continue; // not exercised in 4D
  auto v=field<T>(d,kind);SZ::Config f;f=SZ::Config(d[0]);f.setDims(d.begin(),d.end());f.blockSize=d.size()==1?128:d.size()==2?16:6;f.pred_dim=d.size();f.stride=f.blockSize;
  f.cmprAlgo=c.algo;f.lorenzo=c.l;f.lorenzo2=c.l2;f.regression=c.r;f.regression2=c.r2;f.interpAlgo=c.interp;f.interpDirection=c.dir<0?SZ::factorial(d.size())-1:c.dir;f.quantbinCnt=c.bins;f.openmp=c.omp;if(c.blk)f.interpBlockSize=c.blk;
  f.errorBoundMode=SZ::EB_REL;f.relErrorBound=1e-3;f.absErrorBound=1e-3;
  size_t n=0;string b="data/"+string(ty)+to_string(id++);char*z=SZ_compress<T>(f,v.data(),n);
  SZ::Config g;T*o=SZ_decompress<T>(g,z,n);double e=0;for(size_t i=0;i<v.size();i++)e=max(e,fabs((double)o[i]-v[i]));
  wr(b+".sz",z,n);wr(b+".dec",o,v.size());
  m<<b<<"\t"<<ty<<"\t";for(size_t i=0;i<d.size();i++)m<<(i?",":"")<<d[i];m<<"\t"<<kind<<"\t"<<c.name<<"\t"<<n<<"\n";m.flush();
  delete[]z;delete[]o;}
}
int bad=0;
template<class T> void back(string p,double eb){auto rd=[](string q){ifstream i(q,ios::binary);return string(istreambuf_iterator<char>(i),{});};
 string z=rd(p+".rsz"),r=rd(p+".raw");SZ::Config g;T*o=SZ_decompress<T>(g,&z[0],z.size());const T*v=(const T*)r.data();double e=0;for(size_t i=0;i<r.size()/sizeof(T);i++)e=max(e,fabs((double)o[i]-v[i]));
 bad|=!(e<=eb);fprintf(stderr,"REV %s maxerr=%g bound=%g %s\n",p.c_str(),e,eb,e<=eb?"OK":"EXCEEDS");}
int main(int c,char**a){if(c>1){ifstream m("rev.tsv");string p,t;double e;while(m>>p>>t>>e)t=="f32"?back<float>(p,e):back<double>(p,e);return bad;}
 ofstream m("man.tsv");go<float>(m,"f32");go<double>(m,"f64");}
