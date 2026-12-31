#pragma once
#include <thread>
#include <cerrno>
#include <chrono>
#include <ctime>
#include <cstddef>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <process.h>
#include <io.h>
#else
#include <unistd.h>
#include <sys/statvfs.h>
#include <sys/wait.h>
#include <fcntl.h>
#ifdef __linux__
#include <sched.h>
#endif
#endif
namespace host {
inline void environment(const char* key,const char* value){
#ifdef _WIN32
    bridge::check(_putenv_s(key,value?value:"")==0,"Cannot update process environment");
#else
    bridge::check((value?setenv(key,value,1):unsetenv(key))==0,"Cannot update process environment");
#endif
}
inline int id(){
#ifdef _WIN32
    return _getpid();
#else
    return getpid();
#endif
}
// Microsoft C runtime argument quoting. Always quote, including empty arguments.
inline std::string windowsArgument(const std::string& arg){
    std::string result(1,'"');
    size_t pending=0;
    for(char c:arg){
        if(c=='\\'){++pending;continue;}
        result.append(c=='"'?pending*2+1:pending,'\\');
        result+=c;
        pending=0;
    }
    result.append(2*pending,'\\');
    return result+'"';
}
inline bool launch(std::vector<std::string> args, const std::string& log={}){
    if(args.empty())return false;
    if(!log.empty()){
        std::ofstream stream(log,std::ios::app);
        if(!stream)return false;
        stream<<"\n["<<args.front();
        for(size_t i=1;i<args.size();++i)stream<<" "<<args[i];
        stream<<"]\n";
    }
#ifdef _WIN32
    // Internal jobs always use the current executable.
    std::vector<char> file(32768);
    DWORD length=GetModuleFileNameA(nullptr,file.data(),static_cast<DWORD>(file.size()));
    if(!length||length>=file.size())return false;
    args[0].assign(file.data(),length);
    std::string line;
    for(const auto& item:args){
        if(!line.empty())line+=' ';
        line+=windowsArgument(item);
    }
    STARTUPINFOA start{};
    PROCESS_INFORMATION process{};
    start.cb=sizeof(start);
    HANDLE output=INVALID_HANDLE_VALUE;
    if(!log.empty()){
        SECURITY_ATTRIBUTES security{sizeof(SECURITY_ATTRIBUTES),nullptr,TRUE};
        output=CreateFileA(log.c_str(),FILE_APPEND_DATA,FILE_SHARE_READ|FILE_SHARE_WRITE,
                           &security,OPEN_ALWAYS,FILE_ATTRIBUTE_NORMAL,nullptr);
        if(output==INVALID_HANDLE_VALUE)return false;
        start.dwFlags=STARTF_USESTDHANDLES;
        start.hStdInput=GetStdHandle(STD_INPUT_HANDLE);
        start.hStdOutput=start.hStdError=output;
    }
    BOOL ok=CreateProcessA(args[0].c_str(),line.data(),nullptr,nullptr,TRUE,0,nullptr,nullptr,&start,&process);
    if(output!=INVALID_HANDLE_VALUE)CloseHandle(output);
    if(!ok){std::cerr<<"Cannot launch program (Windows error "<<GetLastError()<<")\n";return false;}
    CloseHandle(process.hThread);
    DWORD code=1;
    bool done=WaitForSingleObject(process.hProcess,INFINITE)==WAIT_OBJECT_0 &&
              GetExitCodeProcess(process.hProcess,&code) && code==0;
    CloseHandle(process.hProcess);
    return done;
#else
    std::vector<char*> av;
    for(auto& s:args)av.push_back(s.data());
    av.push_back(nullptr);
    auto pid=fork();
    if(pid<0)throw std::runtime_error("Cannot fork worker");
    if(!pid){
        if(!log.empty()){
            int fd=open(log.c_str(),O_WRONLY|O_APPEND|O_CREAT,0600);
            if(fd<0||dup2(fd,1)<0||dup2(fd,2)<0)_exit(126);
            if(fd>2)close(fd);
        }
        execvp(av[0],av.data());_exit(127);
    }
    int status=0;
    pid_t worker;
    do {worker=waitpid(pid,&status,0);} while(worker<0&&errno==EINTR);
    return worker==pid&&WIFEXITED(status)&&!WEXITSTATUS(status);
#endif
}
}
