#pragma once
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace run_folder {
namespace fs=std::filesystem;

inline fs::path parent(){return "tests";}

// A dangling symlink occupies a name too. Previewing a run creates no files.
inline std::string nextName(const fs::path& directory){
    for(size_t i=0;;++i){
        auto name=i?"out-"+std::to_string(i):std::string("out");
        if(!fs::exists(fs::symlink_status(directory/name)))return name;
    }
}

// Each interactive run keeps its settings and report next to the fitted files.
// Mark the container explicitly so a custom directory named results stays local.
inline bool reserve(const fs::path& folder){
    if(!fs::create_directories(folder))return false;
    std::ofstream marker(folder/".bridgeprs-run");
    marker<<"results\n";
    marker.close();
    if(!marker)throw std::runtime_error("Cannot initialise run folder "+folder.string());
    return true;
}
inline fs::path allocate(){
    for(;;){
        auto folder=parent()/nextName(parent());
        if(reserve(folder))return folder;
    }
}
inline bool container(const fs::path& folder){
    return fs::is_regular_file(folder/".bridgeprs-run");
}
inline fs::path reportDirectory(const fs::path& results){
    return results.filename()=="results" && container(results.parent_path())
        ? results.parent_path() : results;
}
}
