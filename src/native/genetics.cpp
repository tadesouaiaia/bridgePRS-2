#include "bridge_stats.hpp"
#include <iomanip>
#include <set>
using namespace std;
using namespace bridge;
namespace {
struct Marker {
 string id,chr;int bp;vector<signed char> g;double p=2;
};
struct LD {
 double r2=0,lo=0,hi=0;
 LD(const Marker&x,const Marker&y,bool ci){
  int h[3][3]={};
  for(size_t i=0;i<x.g.size();++i){
   int u=x.g[i],v=y.g[i];if(u>=0&&v>=0)++h[u][v];
  }
  double a=2*h[0][0]+h[0][1]+h[1][0],b=2*h[0][2]+h[0][1]+h[1][2],
   c=2*h[2][0]+h[1][0]+h[2][1],d=2*h[2][2]+h[1][2]+h[2][1],m=h[1][1];
  double n=a+b+c+d+2*m,p=(a+b+m)/n,q=(a+c+m)/n,den=p*q*(1-p)*(1-q);
  if(!(den>0))return;
  // Integrate the two possible phases of each double heterozygote.
  double t=m/2;
  for(int j=0;j<500&&m;++j){
   double u=(a+t)*(d+t),v=(b+m-t)*(c+m-t),s=m*u/(u+v);
   if(abs(s-t)<1e-11)break;
   t=s;
  }
  double D=(a+t)/n-p*q;r2=D*D/den;
  if(!ci)return;
  if(D<0){swap(a,b);swap(c,d);q=1-q;}
  double mx=min(p*(1-q),q*(1-p)),ll[101],top=-INFINITY,total=0;
  auto term=[](double k,double f){return k*log(max(1e-15,f));};
  for(int j=0;j<=100;++j){
   double w=p*q+mx*j/100,x=p-w,y=q-w,z=1-p-q+w;
   ll[j]=term(a,w)+term(b,x)+term(c,y)+term(d,z)+term(m,w*z+x*y);
   top=max(top,ll[j]);
  }
  for(double&v:ll)total+=v=exp(v-top);
  double l=0,r=0;
  for(int j=0;j<=100;++j){
   if(l<=.05*total)lo=(j-1)*.01;
   if(r<=.05*total)hi=(101-j)*.01;
   l+=ll[j];r+=ll[100-j];
  }
 }
};
}
int genetics_main(string op,int argc,char**argv)try{
 map<string,vector<string>> args;
 for(int i=0;i<argc;){
  string k=argv[i++];check(k.substr(0,2)=="--","Expected flag");
  auto&v=args[k];while(i<argc&&string(argv[i]).substr(0,2)!="--")v.push_back(argv[i++]);
 }
 const set<string> supported={"--bfile","--chr","--out","--extract","--keep","--maf","--score","--clump","--clump-snp-field","--clump-field","--clump-p1","--clump-p2","--clump-kb","--clump-r2","--blocks","--blocks-min-maf","--blocks-strong-lowci","--blocks-strong-highci","--blocks-recomb-highci","--blocks-max-kb","--blocks-inform-frac"};
 for(auto&[k,v]:args)check(supported.count(k),"Unsupported flag "+k);
 check(args.count("--"+op),"Missing operation argument");
 auto get=[&](string k,string def=""){return args.count(k)?args.at(k).at(0):def;};
 string path=get("--bfile"),out=get("--out","plink");
 Bed data(path);Table fam(path+".fam",false),bim(path+".bim",false);
 set<pair<string,string>> keep;set<string> extract;
 if(args.count("--keep")){Table tab(get("--keep"),false);for(auto&r:tab.rows)keep.insert({r[0],r.at(1)});}
 if(args.count("--extract")){Table tab(get("--extract"),false);for(auto&r:tab.rows)extract.insert(r[0]);}
 vector<int> ix;
 for(int i=0;i<(int)fam.rows.size();i++){
  auto&r=fam.rows[i];if(!args.count("--keep")||keep.count({r[0],r[1]}))ix.push_back(i);
 }
 check(!ix.empty(),"No samples");
 vector<Marker> v;map<string,double> pv;map<string,pair<string,double>> weights;
 bool sum=false;
 if(op=="clump"){
  Table tab(get("--clump"));int id=tab.col(get("--clump-snp-field","SNP")),p=tab.col(get("--clump-field","P"));
  for(auto&r:tab.rows){double x=num(r.at(p));if(x>=0&&x<=1)pv.emplace(r.at(id),x);}
 }
 if(op=="score"){
  auto&s=args.at("--score");check(s.size()>=4,"Specify score file and three column numbers");
  int id=stoi(s[1])-1,al=stoi(s[2])-1,bt=stoi(s[3])-1;
  sum=find(s.begin(),s.end(),"sum")!=s.end();
  Table tab(s[0],find(s.begin(),s.end(),"header")!=s.end());
  for(auto&r:tab.rows){char*end;double b=strtod(r.at(bt).c_str(),&end);if(!*end&&isfinite(b))weights.emplace(r.at(id),make_pair(r.at(al),b));}
 }
 vector<double> scores(ix.size());vector<int> cnt(ix.size()),cnt2(ix.size());int used=0;
 double maf=stod(get("--maf","0"));if(op=="blocks")maf=max(maf,stod(get("--blocks-min-maf","0.05")));
 for(size_t i=0;i<bim.rows.size();i++){
  auto&r=bim.rows[i];string id=r[1];
  if((args.count("--chr")&&r[0]!=get("--chr"))||(args.count("--extract")&&!extract.count(id))||(op=="score"&&!weights.count(id)))continue;
  Marker x{id,r[0],stoi(r[3]),{}};int n=0,k=0;
  for(int j:ix){double f=data.dose(i,j);x.g.push_back(isnan(f)?-1:int(f));if(!isnan(f)){k+=int(f);n+=2;}}
  if(!n||min(k,n-k)<n*maf)continue;
  if(op=="score"){
   auto [al,b]=weights.at(id);if(al!=r[4]&&al!=r[5])continue;
   ++used;
   for(size_t j=0;j<ix.size();j++){
    double g=x.g[j]<0?2.*k/n:x.g[j];if(al==r[5])g=2-g;
    scores[j]+=b*g;if(x.g[j]>=0){cnt[j]+=2;cnt2[j]+=int(g);}
   }
  }else{if(pv.count(id))x.p=pv[id];v.push_back(std::move(x));}
 }
 int N=v.size();
 if(op=="score"){
  check(used>0,"No usable weights");ofstream f(out+".profile");check(bool(f),"Cannot write profile");
  f<<"FID IID PHENO CNT CNT2 "<<(sum?"SCORESUM":"SCORE")<<"\n";
  for(size_t j=0;j<ix.size();j++){auto&r=fam.rows[ix[j]];f<<r[0]<<" "<<r[1]<<" "<<(r[4]=="0"?"-9":r[5])<<" "<<cnt[j]<<" "<<cnt2[j]<<" "<<scores[j]/(sum?1:2*used)<<"\n";}
 }else if(op=="clump"){
  double p1=stod(get("--clump-p1","0.0001")),p2=stod(get("--clump-p2","0.01")),cut=stod(get("--clump-r2","0.5"));
  int span=round(1000*stod(get("--clump-kb","250")));
  vector<int> order;vector<bool> taken(N);
  for(int i=0;i<N;i++)if(v[i].p<=p1)order.push_back(i);
  stable_sort(order.begin(),order.end(),[&](int i,int j){return v[i].p<v[j].p;});
  ofstream f(out+".clumped");check(bool(f),"Cannot write clumps");
  int width=3+int(bim.rows.at(0).at(1).size());
  f<<" CHR    F"<<setw(width)<<"SNP"<<"         BP        P    TOTAL   NSIG    S05    S01   S001  S0001    SP2\n";
  for(int i:order)if(!taken[i]){
   auto&x=v[i];taken[i]=true;string sp;int bins[5]={},total=0;
   for(int j=0;j<N;j++){
    auto&y=v[j];if(taken[j]||y.p>1||x.chr!=y.chr||abs(y.bp-x.bp)>span||LD(x,y,false).r2<=cut)continue;
    taken[j]=true;++total;double p=y.p;
    bins[(p<=.05)+(p<=.01)+(p<=.001)+(p<=.0001)]++;
    if(p<=p2)sp+=(sp.empty()?"":",")+y.id+"(1)";
   }
   double scale=x.p>1e-290?pow(10,2-floor(log10(x.p))):1;
   double rounded=x.p>1e-290?nearbyint(x.p*scale)/scale:x.p;
   f<<setw(4)<<x.chr<<setw(5)<<1<<" "<<setw(width-1)<<x.id<<" "<<setw(10)<<x.bp<<" "<<setw(10)<<setprecision(3)<<rounded<<setw(9)<<total;
   for(int b:bins)f<<setw(7)<<b;
   f<<" "<<(sp.empty()?"NONE":sp)<<"\n";
  }
  f<<"\n\n";
 }else{
  // Standalone "call blocks" uses the same cutoffs as pipeline.cpp.
  double low=stod(get("--blocks-strong-lowci","0.51"));
  double high=stod(get("--blocks-strong-highci","0.831"));
  double rec=stod(get("--blocks-recomb-highci","0.55"));
  double frac=stod(get("--blocks-inform-frac","0.1"));
  int span=round(1000*stod(get("--blocks-max-kb","500")));
  vector<vector<LD>> links(N);vector<tuple<int,int,int>> candidates;
  for(int i=0;i<N;i++)for(int j=i+1;j<N&&v[j].chr==v[i].chr&&v[j].bp-v[i].bp<=span;j++){
   links[i].emplace_back(v[i],v[j],true);auto&z=links[i].back();
   if(j-i>=2&&z.lo>=(j-i<4?low:low+.01)&&z.hi>high)candidates.emplace_back(v[i].bp-v[j].bp,i,j);
  }
  sort(candidates.begin(),candidates.end());vector<bool> usedbp(N);map<int,int> blocks;
  for(auto [neg,i,j]:candidates){
   if(count(usedbp.begin()+i,usedbp.begin()+j+1,true))continue;
   int strong=0,recomb=0;
   for(int u=i;u<j;u++)for(int w=u+1;w<=j;w++){
    auto&z=links[u][w-u-1];if(z.lo>=(j-i<4?low:low+.01)&&z.hi>high)strong++;else if(z.hi<rec)recomb++;
   }
   // Empirical small-region criteria calibrated on the supplied autosomal panels.
   int minimum=(j-i<4?1:(j-i==4?6:7));
   if(strong+recomb>=minimum&&strong>frac*(strong+recomb)){
    blocks[i]=j;fill(usedbp.begin()+i,usedbp.begin()+j+1,true);
   }
  }
  ofstream f(out+".blocks.det"),b(out+".blocks");check(f&&b,"Cannot write blocks");
  f<<" CHR          BP1          BP2           KB  NSNPS SNPS\n";
  for(auto [i,j]:blocks){
   f<<setw(4)<<v[i].chr<<setw(13)<<v[i].bp<<setw(13)<<v[j].bp<<setw(13)<<(v[j].bp-v[i].bp+1)*.001<<setw(7)<<j-i+1;
   b<<"*";for(int u=i;u<=j;u++){f<<(u==i?" ":"|")<<v[u].id;b<<" "<<v[u].id;}f<<"\n";b<<"\n";
  }
 }
 return 0;
}catch(exception&e){cerr<<op<<": "<<e.what()<<"\n";return 2;}
