// Shared GWAS file reader, tokenization and column aliases for the pipeline and GUI.
string trim(string s){
 auto a=s.find_first_not_of(" \t\r\n");return a==string::npos?"":s.substr(a,s.find_last_not_of(" \t\r\n")-a+1);
}
string norm(string s){
 string z;for(unsigned char c:s)if(isalnum(c))z+=toupper(c);return z;
}
struct InputLine {
 gzFile f; string path;size_t line=0;
 InputLine(string p):f(gzopen(p.c_str(),"rb")),path(p){check(f,"Cannot open "+p);}
 ~InputLine(){gzclose(f);}
 bool next(string&s){
  char buf[16384];s.clear();
  while(gzgets(f,buf,sizeof buf)){
   s+=buf;if(s.back()=='\n')break;
  }
  if(s.empty()){int e;gzerror(f,&e);check(e==Z_OK||e==Z_STREAM_END,"Read error "+path);return false;}
  line++;while(!s.empty()&&(s.back()=='\n'||s.back()=='\r'))s.pop_back();
  if(line==1&&s.rfind("\xEF\xBB\xBF",0)==0)s.erase(0,3);
  return true;
 }
};
SS tokens(const string&line,char sep){
 if(!sep)return fields(line);
 SS row;string item;bool quoted=false;
 for(size_t j=0;j<line.size();j++){
  char c=line[j];
  if(c=='"'){
   if(quoted&&j+1<line.size()&&line[j+1]=='"'){item+='"';j++;}
   else quoted=!quoted;
  }else if(c==sep&&!quoted){row.push_back(trim(item));item.clear();}
  else item+=c;
 }
 check(!quoted,"Unclosed quoted field");row.push_back(trim(item));return row;
}
const map<string,SS> aliases={
 {"SNPID",{"ID","SNP","SNPID","RSID","VARIANTID","MARKERNAME","MARKER"}},
 {"ALT",{"A1","EA","EFFECTALLELE","ALLELE1","CODEDALLELE","TESTEDALLELE"}},
 {"REF",{"REF","A2","NEA","OTHERALLELE","NONEFFECTALLELE","ALLELE0","ALLELE2","OA"}},
 {"BETA",{"B","BETA","EFFECT","ESTIMATE","EFFECTSIZE","LINEARBETA","OR","ODDSRATIO","LOGOR","LNOR","LOGODDS","LOGISTICBETA","LOGODDSRATIO","LOGITBETA","LNBETAOR"}},
 {"P",{"P","PV","PVAL","PVALUE","PVALUES","PVALNOMINAL"}},
 {"CASES",{"NCASE","NCASES","CASES"}},{"CONTROLS",{"NCONTROL","NCONTROLS","CONTROLS","NCONT"}},
 {"SE",{"SE","SEOR","ORSE","LOGORSTDERR","LOGORSE","STDERR","STDERROR","STANDARDERR","STANDARDERROR","SEBETA","BETASE","SELOGOR","LOGORSE"}},
 {"FREQ",{"A1FREQ","EAF","EFFECTALLELEFREQUENCY","EFFECTALLELEFREQ","A1FREQUENCY","FREQ1","FRQ","FREQ","AF"}},
 {"CHR",{"CHR","CHROM","CHROMOSOME"}},{"POS",{"BP","POS","POSITION","BASEPAIRLOCATION","BASEPAIRPOSITION"}},
 {"N",{"N","OBSCT","SAMPLESIZE","NTOTAL","TOTALN","NOBS"}}
};
