// Select one parameter tuple from independent conditional simulations,
// then recompute loci and precision using the complete observed GWAS.
bool refitMode(const string& s){return s=="60chr";}
bool fixedSummary(const Pop& b){
 return (refitMode(b.get("MODEL_REFIT"))&&b.get("MODEL_FOLDS")=="0")||
        (b.get("MODEL_VERSION")=="2"&&b.get("MODEL_METHOD")=="IndependentSummary");
}
bool refitBase(const Fit& full,unsigned seed,bool sharedDraws){
 const Pop& b=full.p;
 // Default paired and full-data routes use exactly the same simulated GWAS
 // and candidate effects. Only their variance calculation and selection differ.
 const string scratch=sharedDraws?root+"/"+b.pop:full.dir+"selection.tmp";
 if(!sharedDraws){
  check(fs::create_directory(scratch),"Refit scratch directory already exists");
  prepare(b,5,seed,scratch);
 }
 const double nTune=num(b.N)*.4;
 vector<double> sum;
 vector<int> active;
 SS names;bool anyLoci=false;
 ofstream scores(full.dir+"selection.tsv");
 scores<<"fold\tmodel\tcross\tvariance\tscore\tstatus\tfold_best\tsnps\n"<<setprecision(17);
 ui.task("Selecting one "+b.pop+" model using five 60/40 draws");
 for(int f=1;f<=5;++f){
  string ix=to_string(f);
  Fit fit(b,true,scratch+"/fold"+ix,true);
  if(!sharedDraws)fit.train();
  run(SS{"all_snp_weights","--stage1",fit.m1,"--blockdir",scratch+"/blocks","--fold",ix,
         "--workdir",scratch,"--refit-var","chr"}+b.ref());
  Table grid(fit.dir+"prs_sumstats/refit_grid.tsv");
  check(grid.rows.size()==320,"Incomplete candidate grid for "+b.pop);
  if(f==1){sum.resize(grid.rows.size());active.resize(grid.rows.size());}
  vector<double> score;
  SS status;
  int best=-1;
  for(size_t j=0;j<grid.rows.size();++j){
   const auto& r=grid.rows[j];
   if(f==1)names.push_back(r.at(0));
   check(names[j]==r.at(0),"Refit grid mismatch");
   const double cross=num(r.at(1)),var=num(r.at(2));
   check(isfinite(cross)&&isfinite(var)&&var>=0,"Invalid held-out moment");
   const double value=var>0?pow(cross/nTune,2)/var:0.;
   check(isfinite(value),"Invalid selection score");
   score.push_back(value);
   status.push_back(var>0?"eligible":r.at(3)=="0"?"no_loci":"constant");
   sum[j]+=value;
   if(var>0){
    active[j]++;
    if(best<0||value>score[best])best=int(j);
   }
  }
  for(size_t j=0;j<grid.rows.size();++j){
   const auto& r=grid.rows[j];
   scores<<ix<<"\t"<<names[j]<<"\t"<<r.at(1)<<"\t"<<r.at(2)<<"\t"<<score[j]
         <<"\t"<<status[j]<<"\t"<<(best==int(j))<<"\t"<<r.at(3)<<"\n";
  }
  note("REFIT_DRAW="+ix+"  POP="+b.pop+"  N_TUNE="+fmt(nTune)+"  FITTED_SNPS="+grid.rows.front().at(3)+
       "  BEST="+(best<0?string("NONE"):names[best]));
  anyLoci|=grid.rows.front().at(3)!="0";
  if(best<0)check(emptyFold=="skip","No usable base score in split "+ix);
 }
 scores.close();check(bool(scores),"Failed to save per-draw diagnostics");
 int best=-1;
 for(size_t j=0;j<sum.size();++j)
  if(active[j]&&(best<0||sum[j]>sum[best]))best=int(j);
 if(!anyLoci||best<0){if(anyLoci)note("No nonconstant base candidates across all five draws in "+b.pop);if(!sharedDraws)fs::remove_all(scratch);ui.complete();return false;}
 auto params=split(names[best],'_');
 check(params.size()==4,"Invalid refit parameter name");
 ofstream out(full.params);
 out<<"S.opt lambda.opt p.opt\n"<<params[2]<<" "<<params[1]<<" "<<params[3]<<"\n";
 out.close();check(bool(out),"Cannot write final parameter file");
 note("REFIT_SELECTED="+names[best]+"  METHOD=60chr  POP="+b.pop+"  ACTIVE="+to_string(active[best])+
      "  MEAN_SCORE="+fmt(sum[best]/5.)+"  FULL_N="+b.N);
 ui.complete();
 if(!sharedDraws)fs::remove_all(scratch);
 return true;
}
bool refitStudy(Fit& full,unsigned seed,bool sharedDraws){
 const string mode="60chr";
 const Pop& b=full.p;
 if(!refitBase(full,seed,sharedDraws))return false;
 full.train("clump");  // No full-data tuning. Recompute clumps before the selected precision fit.
 full.precision();
 string port=exportBase(full);
 size_t snps=0,clumps=0;
 for(int chr:chromosomes()){
  Table w(full.prior+"_beta_bar_chr"+to_string(chr)+".txt.gz");
  set<string> loci;
  for(const auto&r:w.rows)loci.insert(r.at(w.col("clump.id")));
  clumps+=loci.size();snps+=w.rows.size();
 }
 Table scores(full.dir+"selection.tsv"),p(full.params);
 const auto& param=p.rows.at(0);
 string winner="beta_"+param.at(1)+"_"+param.at(0)+"_"+param.at(2);
 size_t usable=0,matches=0,eligible=0;
 set<string> winners;
 double mean=0;
 for(const auto& row:scores.rows){
  if(row.at(6)=="1"){++usable;winners.insert(row.at(1));matches+=winner==row.at(1);}
  if(row.at(1)==winner){mean+=num(row.at(4));eligible+=row.at(5)=="eligible";}
 }
 check(eligible>0,"Invalid aggregate selection");
 const size_t ports=Table(port).rows.size();
 ofstream stats(full.dir+"refit.tsv");
 stats<<"pop\tmode\tN\tseed\tfolds\tusable\tselected\tS\tlambda\tp\tmean\tdistinct\tmatches\tclumps\tsnps\tport_snps\tactive\n";
 stats<<b.pop<<"\t"<<mode<<"\t"<<b.N<<"\t"<<seed<<"\t5\t"<<usable<<"\t"<<winner
      <<"\t"<<param.at(0)<<"\t"<<param.at(1)<<"\t"<<param.at(2)<<"\t"<<setprecision(17)<<mean/5.
      <<"\t"<<winners.size()<<"\t"<<matches<<"\t"<<clumps<<"\t"<<snps<<"\t"<<ports<<"\t"<<eligible<<"\n";
 stats.close();check(bool(stats),"Could not save full refit summary");
 if(!snps||!clumps)return false;
 if(!ports)note("WARNING No prior-derived portable SNPs met the selected cutoff in "+b.pop);
 return true;
}

// The portable score is optional. It has its own selected parameters, and
// reuses the full-GWAS clump definitions without changing the transfer prior.
string buildPortable(const Fit& full){
 const Pop& b=full.p;
 ui.stage("Prepare a separate portable score for "+b.pop);
 string output=full.dir+"port";
 check(fs::create_directory(output),"Could not create "+output);
 string scratch=output+"/fit.tmp";
 Fit fit(b,true,scratch,false);
 fit.cl=full.cl;
 bool unavailable=false;
 tuneBase(fit,b,&unavailable);
 if(!unavailable){
  fit.precision();
  string weights=exportBase(fit);
  fs::copy_file(fit.params,output+"/parameters.dat");
  fs::copy_file(fit.pred+"_summary_grid.tsv",output+"/selection.tsv");
  if(Table(weights).rows.empty())unavailable=true;
  else fs::rename(weights,output+"/weights.dat");
 }
 fs::remove_all(scratch);
 if(unavailable){
  note("WARNING No separate portable score for "+b.pop+". The transferable prior is unchanged.");
  return "empty";
 }
 note("PORT_WEIGHTS="+output+"/weights.dat  PORT_PARAMETERS="+output+"/parameters.dat");
 return "separate";
}
