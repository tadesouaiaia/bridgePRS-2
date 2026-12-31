#pragma once
#include <filesystem>
#include <string>
#include <vector>
#include <iomanip>
#include <sstream>
#include "platform.hpp"

extern std::string executable;
namespace plotting {
namespace fs=std::filesystem;

inline fs::path folder(){
 std::error_code ec;
#ifdef _WIN32
 std::vector<char> p(32768);
 DWORD n=GetModuleFileNameA(nullptr,p.data(),static_cast<DWORD>(p.size()));
 if(n&&n<p.size())return fs::path(p.data()).parent_path();
#elif defined(__linux__)
 auto path=fs::read_symlink("/proc/self/exe",ec);
 if(!ec)return path.parent_path();
#endif
 auto path2=fs::canonical(executable,ec);
 return ec?fs::path():path2.parent_path();
}
inline std::string quote(std::string v){
 if(!v.empty()&&v.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-/\\:")==std::string::npos)return v;
 std::string text="'";
 for(char c:v)if(c==39){
#ifdef _WIN32
  text+="''";
#else
  text+="'\\''";
#endif
 }else text+=c;
 return text+"'";
}
inline std::string command(const std::string& out){
 std::error_code ec;
 auto target=out;
 auto rel=fs::path(out).lexically_relative(fs::current_path(ec));
 if(!rel.empty()&&*rel.begin()!=".."&&rel.string().front()!='-')target=rel.string();
 std::string bin=quote(executable);
#ifdef _WIN32
 if(bin.front()==39)bin="& "+bin;
#endif
 return bin+" tools plot "+quote(target);
}
fs::path write(const fs::path& run, const fs::path& output={}, bool comparisonOnly=false, std::size_t tutorialScores=0, bool finishingRun=false);
int cli(int argc,char** argv);
}
