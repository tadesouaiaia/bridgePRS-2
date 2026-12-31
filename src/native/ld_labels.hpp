#pragma once
#include <algorithm>
#include <cctype>
#include <filesystem>
#include <string>
#include <vector>

namespace ld_panel {
using Labels=std::vector<std::string>;

// Only offer population names the config writer can use. The normal data
// checks still verify the contents of the chosen ID list against the FAMs.
inline Labels discover(const std::filesystem::path& folder) {
    namespace fs=std::filesystem;
    Labels result;
    if(folder.empty())return result;
    const std::string suffix="_IDs.txt";
    std::error_code ec;
    fs::directory_iterator it(folder,ec),end;
    for(;!ec && it!=end;it.increment(ec)) {
        auto name=it->path().filename().u8string();
        if(name.size()<=suffix.size() || name.compare(name.size()-suffix.size(),suffix.size(),suffix))continue;
        name.resize(name.size()-suffix.size());
        if(name.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=std::string::npos)continue;
        std::error_code err;
        if(it->is_regular_file(err) && it->file_size(err)>0 && !err)result.push_back(name);
    }
    if(ec)return {};
    std::sort(result.begin(),result.end());
    return result;
}

inline std::string match(const Labels& labels,const std::string& name) {
    std::string found;
    unsigned count=0;
    for(auto& s:labels) {
        if(s==name)return s;
        if(std::equal(s.begin(),s.end(),name.begin(),name.end(),[](unsigned char a,unsigned char b){
            return std::tolower(a)==std::tolower(b);
        })) {found=s;++count;}
    }
    return count==1?found:"";
}

inline std::string summary(const Labels& labels) {
    if(labels.empty())return "No *_IDs.txt files found";
    std::string text="Found ";
    for(size_t i=0;i<labels.size();++i) {
        if(i)text+=", ";
        text+=labels[i];
    }
    return text.size()>48?"Found "+std::to_string(labels.size())+" LD populations":text;
}
} // namespace ld_panel
