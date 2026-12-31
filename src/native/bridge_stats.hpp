#pragma once
#include <algorithm>
#include <cmath>
#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <filesystem>
#include <zlib.h>
#ifndef BRIDGE_SYSTEM_LAPACK
std::vector<double> portableInverse(const std::vector<double>&,int);
#endif
namespace bridge {
using std::string; using std::vector;
namespace fs=std::filesystem;
// Pipeline children inherit the exact list of available autosomes.
inline vector<int> chromosomes(){
 vector<int> out;
 const char* mask=std::getenv("BRIDGE_AUTOSOME_MASK");
 for(int j=1;j<=22;j++)if(!mask||string(mask).size()!=22||mask[j-1]=='1')out.push_back(j);
 return out;
}
inline void check(bool ok,const string& msg){if(!ok)throw std::runtime_error(msg);}
// A bare output prefix refers to the current directory.
inline void ensure_output_parent(const fs::path& file) {
 const auto dir = file.parent_path();
 if (!dir.empty()) fs::create_directories(dir);
}
inline bool exists(const string& path){return fs::exists(path);}
inline vector<string> split(const string&s,char sep){vector<string> out;std::stringstream in(s);string x;while(std::getline(in,x,sep))out.push_back(x);return out;}
inline string unquote(string s){if(s.size()>=2&&s.front()=='"'&&s.back()=='"')return s.substr(1,s.size()-2);return s;}
inline vector<string> fields(const string&s){std::istringstream in(s);vector<string> out;string x;while(in>>x)out.push_back(unquote(x));return out;}
inline string upper(string s){for(auto&c:s)c=std::toupper((unsigned char)c);return s;}
inline string complement(const string&s){if(s=="A")return"T";if(s=="T")return"A";if(s=="C")return"G";if(s=="G")return"C";return s;}
inline double num(const string& s) {
 if (s=="NA" || s=="NaN" || s.empty()) return NAN;
 // GWAS p-values can be subnormal. stod throws for ERANGE even when
 // strtod returned a usable finite double. Values below the smallest
 // representable magnitude round to zero, as for reported zero p-values.
 const char* first=s.c_str();
 char* end=nullptr;
 errno=0;
 const double x=std::strtod(first,&end);
 const bool overflow=errno==ERANGE && (!std::isfinite(x) || std::abs(x)>1);
 if (end==first || end!=first+s.size() || overflow)
     throw std::runtime_error("Invalid number: "+s);
 return x;
}
inline string fmt(double x){if(std::isnan(x))return "";if(std::isinf(x))return x>0?"Inf":"-Inf";if(x==0)return "0";char buf[64];snprintf(buf,sizeof(buf),"%.15g",x);return buf;}
inline vector<double> numbers(const string&s){vector<double> v;for(auto&x:split(s,','))v.push_back(num(x));return v;}
inline vector<string> lines(const string&path){gzFile f=gzopen(path.c_str(),"rb");check(f!=nullptr,"Cannot read "+path);vector<string> out;char buf[65536];string line;while(gzgets(f,buf,sizeof(buf))){line+=buf;if(!line.empty()&&line.back()=='\n'){line.pop_back();if(!line.empty()&&line.back()=='\r')line.pop_back();if(!line.empty())out.push_back(line);line.clear();}}if(!line.empty())out.push_back(line);int e;gzerror(f,&e);gzclose(f);check(e==Z_OK||e==Z_STREAM_END,"Read error: "+path);return out;}
struct Writer{gzFile f;explicit Writer(const string&p):f(gzopen(p.c_str(),"wb")){check(f!=nullptr,"Cannot write "+p);}~Writer(){if(f)gzclose(f);}void line(const string&s){check(gzwrite(f,s.data(),s.size())==(int)s.size(),"Write error");gzputc(f,'\n');}};
inline string join(const vector<string>&v,char sep=','){string s;for(size_t i=0;i<v.size();i++){if(i)s+=sep;s+=v[i];}return s;}
struct Table{vector<string> header;vector<vector<string>> rows;std::unordered_map<string,int> idx;
 explicit Table(const string&path,bool hasheader=true){auto l=lines(path);check(l.size()>0,"Empty table "+path);char sep=l[0].find(',')!=string::npos&&l[0].find('\t')==string::npos&&l[0].find(' ')==string::npos?',':'\0';auto parse=[&](const string&v){auto w=sep?split(v,sep):fields(v);if(sep&&!v.empty()&&v.back()==sep)w.emplace_back();for(auto&x:w)x=unquote(x);return w;};if(hasheader){header=parse(l[0]);for(size_t i=0;i<header.size();i++)idx.emplace(header[i],i);}for(size_t i=hasheader?1:0;i<l.size();i++){auto w=parse(l[i]);if(!w.empty()){check(w.size()>=header.size(),"Short row in "+path+" at line "+std::to_string(i+1));rows.push_back(std::move(w));}}}
 int col(const string&s)const{auto it=idx.find(s);check(it!=idx.end(),"Missing column "+s);return it->second;}
};
struct Args{std::map<string,string> a;Args(int argc,char**argv){std::map<string,string> alias={{"-c","--clump.stem"},{"-s","--sumstats"},{"-b","--beta.stem"},{"-l","--lambda"}};for(int i=0;i<argc;i++){string k=argv[i];if(alias.count(k))k=alias[k];check(k.rfind("--",0)==0,"Unknown argument "+k);check(i+1<argc,"Missing value "+k);a[k]=argv[++i];}}string get(const string&k,const string&d="")const{auto i=a.find(k);return i==a.end()?d:i->second;}string req(const string&k)const{auto s=get(k);check(!s.empty(),"Missing "+k);return s;}bool flag(const string&k,bool d=false)const{auto s=upper(get(k,d?"1":"0"));return s=="1"||s=="TRUE"||s=="T";}};
struct Variant{string id,a1,a0;};
struct Bed{
 vector<Variant> variants;vector<string> iids;std::unordered_map<string,size_t> vi,ii;vector<unsigned char> data;size_t stride;
 explicit Bed(const string&prefix){Table fam(prefix+".fam",false),bim(prefix+".bim",false);for(auto&w:fam.rows){ii.emplace(w.at(1),iids.size());iids.push_back(w.at(1));}for(auto&w:bim.rows){vi.emplace(w.at(1),variants.size());variants.push_back({w.at(1),w.at(4),w.at(5)});}stride=(iids.size()+3)/4;std::ifstream f(prefix+".bed",std::ios::binary);check(bool(f),"Cannot open bed: "+prefix);unsigned char hdr[3];f.read((char*)hdr,3);check(hdr[0]==108&&hdr[1]==27&&hdr[2]==1,"Expected SNP-major BED");data.resize(stride*variants.size());f.read((char*)data.data(),data.size());check(size_t(f.gcount())==data.size(),"Truncated bed");}
 vector<size_t> ids(const vector<string>&requested)const{vector<size_t>x;std::unordered_set<size_t> seen;for(auto&id:requested){auto it=ii.find(id);if(it!=ii.end()&&seen.insert(it->second).second)x.push_back(it->second);}return x;}
 double dose(size_t v,size_t i)const{static const double m[4]={2,NAN,1,0};return m[(data[v*stride+i/4]>>(2*(i%4)))&3];}
};
inline int allele_switch(const string&x,const string&y,const string&a,const string&b,bool strand){if(x==b&&y==a)return -1;if(x==a&&y==b)return 1;if(strand){if(x==complement(b)&&y==complement(a))return -1;if(x==complement(a)&&y==complement(b))return 1;}return 0;}
inline bool unambiguous(const string&a,const string&b){return a.size()==1&&b.size()==1&&string("ACGT").find(a)!=string::npos&&string("ACGT").find(b)!=string::npos&&a!=b&&a!=complement(b);}
inline double mean(const vector<double>&x){long double s=0;size_t n=0;for(double v:x)if(!std::isnan(v)){s+=v;n++;}return n?double(s/n):NAN;}
inline double cov(const vector<double>&x,const vector<double>&y){long double sx=0,sy=0;size_t n=0;for(size_t i=0;i<x.size();i++)if(!std::isnan(x[i])&&!std::isnan(y[i])){sx+=x[i];sy+=y[i];n++;}if(n<2)return NAN;long double mx=sx/n,my=sy/n,t=0;for(size_t i=0;i<x.size();i++)if(!std::isnan(x[i])&&!std::isnan(y[i]))t+=(x[i]-mx)*(y[i]-my);return double(t/(n-1));}
using Matrix=vector<double>; // column major
extern "C" void dgesv_(const int*,const int*,double*,const int*,int*,double*,const int*,int*);
inline vector<double> inv_times(Matrix m,const vector<double>&y){int n=y.size();
#ifdef BRIDGE_SYSTEM_LAPACK
int info=0;vector<int> ip(n);Matrix inv(n*n,0);for(int i=0;i<n;i++)inv[i+n*i]=1;dgesv_(&n,&n,m.data(),&n,ip.data(),inv.data(),&n,&info);check(info==0,"Singular ridge matrix");
#else
Matrix inv=portableInverse(m,n);
#endif
vector<double> x(n,0);for(int i=0;i<n;i++){long double s=0;for(int j=0;j<n;j++)s+=(long double)inv[i+n*j]*y[j];x[i]=s;}return x;}
}
