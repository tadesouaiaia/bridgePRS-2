// Included in pipeline.cpp after Pop. Outcome coding never changes GWAS units.
struct BinaryStats{
 size_t cases=0,controls=0;
 double auc,r2;
 BinaryStats(const vector<double>&y,const vector<double>&x){
  vector<pair<double,int>> ranked;
  check(x.size()==y.size(),"Mismatched outcomes and scores");
  for(size_t i=0;i<y.size();++i){
   check((y[i]==0||y[i]==1)&&isfinite(x[i]),"Binary analysis requires 0/1 outcomes and finite scores");
   cases+=int(y[i]);ranked.emplace_back(x[i],int(y[i]));
  }
  controls=y.size()-cases;check(cases&&controls,"Binary evaluation requires cases and controls");
  sort(ranked.begin(),ranked.end());
  double wins=0,lower=0;
  for(size_t i=0,j;i<ranked.size();i=j){
   size_t n=0;
   for(j=i;j<ranked.size()&&ranked[j].first==ranked[i].first;j++)n+=ranked[j].second;
   double ties=j-i-n;wins+=n*(lower+ties/2);lower+=ties;
  }
  auc=wins/(double(cases)*controls);r2=binary_ve(y,x);
  check(isfinite(r2),"Invalid logistic fit");
 }
 string fields()const{return to_string(cases)+"\t"+to_string(controls)+"\t"+fmt(auc)+"\t"+fmt(r2);}
};
const string binaryHeader="cases\tcontrols\tAUC\tNagelkerke_R2";
void binaryReport(const string&path){
 Table scores(path);vector<double> y,x;
 for(auto&r:scores.rows){y.push_back(num(r.at(scores.col("pheno"))));x.push_back(num(r.back()));}
 BinaryStats b(y,x);string out=root+"/binary_evaluation.tsv";
 ofstream f(out);f<<"N\t"<<binaryHeader<<"\n"<<x.size()<<"\t"<<b.fields()<<"\n";
 f.close();check(bool(f),"Error writing binary evaluation");
 ui.field("Validation","AUC = "+fmt(b.auc)+"    Nagelkerke R2 = "+fmt(b.r2));
 report<<"BINARY_SCORES="<<path<<"\nCASES="<<b.cases<<"\nCONTROLS="<<b.controls<<"\nAUC="<<fmt(b.auc)<<"\nNAGELKERKE_R2="<<fmt(b.r2)<<endl;
}
// Standardize the discovery input once for the repeated 80/20 splits.
string splitInput(const Pop&p,const string&dir){
 string pre=dir+"split_input/chr";fs::create_directories(dir+"split_input");
 vector<string> names;for(auto&r:Table(p.ids,false).rows)names.push_back(r.at(1));
 size_t inferred=0,fromLD=0;
 for(int i:chromosomes()){
  string c=to_string(i);Table t(p.ss+c+p.suffix);
  int id=t.col(p.get("SSF-SNPID","ID")),ea=t.col(p.get("SSF-ALT","A1")),ref=t.col(p.get("SSF-REF","REF")),be=t.col(p.get("SSF-BETA","BETA")),pv=t.col(p.get("SSF-P","P"));
  Bed bed(p.ld+c);auto ids=bed.ids(names);Table bim(p.ld+c+".bim",false);
  Writer w(pre+c+".gz");w.line("POS ID REF A1 A1_FREQ OBS_CT BETA SE P");
  for(auto&r:t.rows){
   auto it=bed.vi.find(r[id]);if(it==bed.vi.end())continue;
   auto j=it->second;auto&v=bed.variants[j];int sign=allele_switch(v.a1,v.a0,r[ea],r[ref],true);if(!sign)continue;
   string af,se;
   if(t.idx.count("A1_FREQ"))af=r[t.col("A1_FREQ")];
   else{
    double d=0,n=0;for(auto k:ids){double x=bed.dose(j,k);if(isfinite(x)){d+=x;n++;}}
    if(!n)continue;
    af=fmt(sign==1?d/(2*n):1-d/(2*n));fromLD++;
   }
   if(t.idx.count("SE"))se=r[t.col("SE")];
   else{
    double prob=num(r[pv]),beta=num(r[be]);if(prob==1&&beta==0)continue;
    check(prob>0&&prob<1&&isfinite(beta)&&beta!=0,"Cannot infer SE at "+r[id]+". Supply SE or nonzero beta and 0<P<1");
    double lo=0,hi=39;for(int k=0;k<60;k++){double z=(lo+hi)/2;if(erfc(z/sqrt(2.))>prob)lo=z;else hi=z;}
    se=fmt(abs(beta)/((lo+hi)/2));inferred++;
   }
   w.line(join({bim.rows.at(j).at(3),r[id],r[ref],r[ea],af,t.idx.count("OBS_CT")?r[t.col("OBS_CT")]:p.N,r[be],se,r[pv]},' '));
  }
 }
 report<<"SPLIT_SE_FROM_BETA_P="<<inferred<<"\nSPLIT_FREQ_FROM_LD="<<fromLD<<endl;
 return pre;
}
