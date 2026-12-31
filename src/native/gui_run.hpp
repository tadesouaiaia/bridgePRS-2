#pragma once
#include <future>
#include <iostream>
#include <mutex>
#include <string>
#include <chrono>

namespace gui {
// The pipeline still writes to the terminal and its regular logs. The
// desktop thread reads a bounded copy, including partial progress lines.
class RunOutput {
    std::mutex mutex;
    std::string text;
    bool changed=false;
    std::future<int> worker;
    class Mirror:public std::streambuf {
        RunOutput& run;
        std::ostream& stream;
        std::streambuf* original;
        std::streamsize xsputn(const char* s,std::streamsize n) override {
            std::lock_guard<std::mutex> lock(run.mutex);
            run.text.append(s,size_t(n));
            if(run.text.size()>262144) {
                auto cut=run.text.find('\n',run.text.size()-196608);
                run.text.erase(0,cut==std::string::npos?run.text.size()-196608:cut+1);
            }
            run.changed=true;
            return original->sputn(s,n);
        }
        int_type overflow(int_type c) override {
            if(traits_type::eq_int_type(c,traits_type::eof()))return traits_type::not_eof(c);
            char ch=traits_type::to_char_type(c);
            return xsputn(&ch,1)==1?c:traits_type::eof();
        }
        int sync() override {return original->pubsync();}
    public:
        Mirror(RunOutput& r,std::ostream& s):run(r),stream(s),original(s.rdbuf(this)) {}
        ~Mirror(){stream.rdbuf(original);}
    };
public:
    template<class Work> explicit RunOutput(Work work) {
        worker=std::async(std::launch::async,[this,work]{
            Mirror out(*this,std::cout),err(*this,std::cerr);
            try {return work();}
            catch(const std::exception& e){std::cerr<<"BridgePRS-2: "<<e.what()<<"\n";return 1;}
        });
    }
    RunOutput(const RunOutput&)=delete;
    ~RunOutput(){if(worker.valid())worker.wait();}
    bool done=false;
    int status=1;
    const char* title()const{return !done?"Running analysis":status?"Analysis failed":"Analysis complete";}
    // Called only by the desktop thread. Join before taking the last snapshot.
    bool poll(std::string& snapshot) {
        if(done)return false;
        if(worker.wait_for(std::chrono::milliseconds(0))==std::future_status::ready) {
            status=worker.get();done=true;
        }
        std::lock_guard<std::mutex> lock(mutex);
        if(!changed&&!done)return false;
        snapshot=text;changed=false;
        return true;
    }
    int wait(){return done?status:worker.get();}
};
}
