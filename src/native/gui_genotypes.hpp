#pragma once
// Included in namespace gui. Read packed, SNP-major PLINK 1 files without
// transforming allele counts or loading the genome into memory.
inline std::size_t bedRows(const fs::path& fam) {
    std::ifstream in(fam);
    std::size_t n=0;
    string line;
    while(std::getline(in,line)) {
        require(bridge::fields(line).size()>=6,"Expected six columns in "+fam.string());
        ++n;
    }
    require(in.eof() && n,"Empty or unreadable PLINK family file "+fam.string());
    return (n+3)/4;
}
inline int autosome(const string& label){
    auto c=label;
    for(auto& a:c)a=char(std::toupper((unsigned char)a));
    if(c.substr(0,3)=="CHR")c.erase(0,3);
    if(c.empty()||c.size()>2||c.find_first_not_of("0123456789")!=string::npos)return 0;
    int n=std::stoi(c);
    return n>=1&&n<=22?n:0;
}
inline void genomeBed(const string& selected,const fs::path& dest={}) {
    auto bed=fs::path(path("a genome-wide .bed file",selected));
    require(bed.extension()==".bed","Choose a PLINK .bed file.");
    auto bim=fs::path(bed).replace_extension(".bim"),fam=fs::path(bed).replace_extension(".fam");
    nonempty(bim);nonempty(fam);
    auto width=bedRows(fam);
    std::ifstream markers(bim), packed(bed,std::ios::binary);
    char head[3];
    packed.read(head,3);
    require(packed && head[0]==0x6c&&head[1]==0x1b&&head[2]==1,"Expected a SNP-major PLINK .bed file.");
    std::array<std::ofstream,23> mb,gb;
    std::array<bool,23> present{};
    const bool save=!dest.empty();
    if(save){
        auto space=fs::space(dest.parent_path().parent_path());
        require(space.available>fs::file_size(bed)+fs::file_size(bim)+22*fs::file_size(fam),
                "Not enough free space for a chromosome copy of "+bed.string());
        require(fs::create_directories(dest),"Already exists: "+dest.string());
    }
    string line,row(width,'\0');
    std::size_t n=0;
    while(std::getline(markers,line)){
        ++n;
        auto fields=bridge::fields(line);
        require(fields.size()==6,"Expected six columns in "+bim.string()+" at line "+std::to_string(n));
        int c=autosome(fields[0]);
        if(save){
            require(bool(packed.read(row.data(),width)),"Truncated genotype file "+bed.string());
            if(c){
                if(!present[c]){
                    auto prefix=dest/("chr"+std::to_string(c));
                    fs::copy_file(fam,prefix.string()+".fam");
                    mb[c].open(prefix.string()+".bim",std::ios::binary);
                    gb[c].open(prefix.string()+".bed",std::ios::binary);
                    gb[c].write(head,3);
                }
                mb[c]<<c<<line.substr(line.find_first_not_of(" \t")+fields[0].size())<<"\n";
                gb[c].write(row.data(),width);
            }
        }
        if(c)present[c]=true;
    }
    require(markers.eof() && fs::file_size(bed)==3+n*width,"PLINK .bed size disagrees with .bim and .fam.");
    std::vector<int> missing;
    for(int c=1;c<=22;++c){
        if(!present[c])missing.push_back(c);
        else if(save){
            mb[c].close();gb[c].close();
            require(mb[c]&&gb[c],"Could not write chromosome "+std::to_string(c));
        }
    }
    require(missing.empty(),"Genome-wide PLINK file missing chromosomes "+ranges(missing));
}
inline void inspectBed(Study& s,bool verify=false) {
    s.bedStatus="Choose one .bed file with its .bim and .fam in the same folder.";
    if(s.bed.empty()&&!verify)return;
    try {
        auto file=path("a PLINK .bed file",s.bed);
        if(s.bedLayout==genomeSet){
            s.bedStatus="One set. Saving creates an extra copy of chromosomes 1-22.";
            if(verify)genomeBed(file);
            return;
        }
        auto prefix=series(file,true).first;
        std::vector<int> missing;
        for(int c=1;c<=22;++c){
            for(auto ext:{".bed",".bim",".fam"}){
                auto f=prefix+std::to_string(c)+ext;
                if(!fs::is_regular_file(f)||!fs::file_size(f)){missing.push_back(c);break;}
            }
        }
        require(missing.empty(),"Missing or incomplete .bed/.bim/.fam sets for chr "+ranges(missing));
        s.bedStatus="Found 22 PLINK sets (chr1-22) from "+fs::path(file).filename().string();
    } catch(const std::exception& e) {s.bedStatus=e.what();if(verify)throw;}
}
inline void prepareBed(const Study& s,const fs::path& dest){
    std::cout<<"Preparing chromosome files for "<<s.pop<<"..."<<std::flush;
    genomeBed(s.bed,dest);
    std::cout<<" Complete\n";
}
