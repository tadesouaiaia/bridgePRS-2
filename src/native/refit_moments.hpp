// Test 99. Added only to the isolated all_snp_weights call used to tune bases.
// Retain only diagonal score moments. The estimator never assembles a dense
// chromosome covariance matrix. All SNPs use the same people per chromosome.
V chromosomeVariance(const Ref& ref,const Rows& rows,const Mat& W){
 const int people=int(ref.ids.size()),n=int(rows.size());
 Mat score=Mat::Zero(people,W.cols());
 constexpr int batch=256;
 for(int start=0;start<n;start+=batch){
  const int width=min(batch,n-start);
  Mat X(people,width);
  for(int j=0;j<width;++j){
   const auto& r=rows.at(start+j);
   const auto index=ref.b.vi.at(r[0]);
   const auto& v=ref.b.variants[index];
   int sign=allele_switch(v.a1,v.a0,r[1],r[2],ref.strand);
   check(sign!=0,"Variance allele mismatch "+r[0]);
   double total=0;int called=0;
   for(int i=0;i<people;++i){
    const double dosage=sign*ref.b.dose(index,ref.ids[i]);
    X(i,j)=dosage;
    if(isfinite(dosage)){total+=dosage;++called;}
   }
   check(called>0,"No LD calls "+r[0]);
   const double meanDose=total/called;
   for(int i=0;i<people;++i)X(i,j)=isfinite(X(i,j))?X(i,j)-meanDose:0.;
  }
  // Do not sum variances by batch. All cross-batch products within a
  // chromosome are included by accumulating the person scores first.
  score.noalias()+=X*W.middleRows(start,width);
 }
 return score.colwise().squaredNorm().transpose()/double(people-1);
}
