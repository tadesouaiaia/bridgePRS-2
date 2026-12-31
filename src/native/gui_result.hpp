#pragma once
#include <string>

namespace gui {
// Written by the pipeline, read by the desktop only after the worker joins.
struct Result {
    std::string folder,pdf,warning;
};
}
int guiPipeline(int,char**,gui::Result&);
