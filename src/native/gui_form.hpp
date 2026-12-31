#pragma once
#include "gui.hpp"

namespace gui {
// Shared state for the two desktop form renderers. Only the wizard accepts
// a study or writes configs. File dialogs and typing update this draft.
struct Form {
    Page& page;
    Strings values;
    string suggested;
    explicit Form(Page& p):page(p) {
        for(const auto& f:p.fields)values.push_back(f.value);
        if(p.fields.front().kind==Workflows)suggested=nextOutput(values.at(1));
    }
    static bool chooser(Kind k) {
        return k==Folder||k==File||k==GwasFile||k==BedFile||k==ConfigPath;
    }
    static bool combo(Kind k) {
        return k==Choice||k==Layout||k==Column||k==LDChoice;
    }
    static bool check(Kind k){return k==Check||k==DisabledCheck;}
    static bool inspect(Kind k){return k==GwasFile||k==BedFile;}
    static bool required(Kind k){return k==SampleSize||k==Column||k==LDChoice;}
    string section(size_t i)const {
        const Field& f=page.fields.at(i);
        if(f.name=="Name")return "Population";
        if(f.name=="Outcome")return "GWAS data";
        if(f.kind==Preview)return page.progress?"":"Command";
        if(f.kind==Column && (!i||page.fields[i-1].kind!=Column))return "Column names";
        if(f.name=="Common SNP list")return "Optional inputs";
        if(f.name=="Genotype layout"&&i==3)return "Target scoring";
        return {};
    }
    int selected(size_t i)const {
        const auto& opts=page.fields[i].options;
        auto it=std::find(opts.begin(),opts.end(),values[i]);
        return it==opts.end()?-1:int(it-opts.begin());
    }
    // Return the dependent control to redraw. Never carry a population
    // selection over to a folder where that population cannot be found.
    int change(size_t i,string value) {
        values.at(i)=std::move(value);
        auto& f=page.fields;
        if(i<=1 && f.size()>2 && f[2].kind==LDChoice) {
            auto& labels=f[2].options;
            if(i==1)labels=ld_panel::discover(clean(values[1]));
            values[2]=ld_panel::match(labels,clean(values[0]));
            return 2;
        }
        if(i==1 && f.front().kind==Workflows && values[2]==suggested) {
            std::error_code ec;
            if(fs::is_directory(values[1],ec)||values[1]==fs::absolute(run_folder::parent()).string()) {
                values[2]=suggested=nextOutput(values[1]);
                return 2;
            }
        }
        if(f[i].kind==ConfigPath && page.commandPreview) {
            values.back()=page.commandPreview(Strings(values.begin(),values.end()-1));
            return int(values.size()-1);
        }
        return -1;
    }
    Action finish(Action a) {
        if(a!=Cancel && a!=RemoveBase)
            for(size_t i=0;i<values.size();++i)
                if(page.fields[i].kind!=Preview)page.fields[i].value=values[i];
        return a;
    }
};
}
