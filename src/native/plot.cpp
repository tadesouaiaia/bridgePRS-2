// Native one-page summary. The layout and bridge artwork follow BridgePlot
// (MIT, see src/licenses/BridgePRS_LICENSE). No graphics runtime is required.
#include "report_data.hpp"
#include "report_pdf.hpp"
#include "plot_command.hpp"
#include "run_folder.hpp"
#include <array>
#include <random>
#include <cstring>

namespace plotting {
namespace {
constexpr Color colors[]={0x2479bc,0xe57d12,0x159254,0x835eac,0xb34960,0x188b9b};
struct Box {double x,y,w,h;};
void logo(Page& page,Box box){
    // Keep the artwork independent of all fitted scores and analysis seeds.
    std::mt19937 rng(unsigned(std::chrono::high_resolution_clock::now().time_since_epoch().count()) ^
                     (unsigned(host::id())*2654435761u));
    constexpr Color skies[]={0x85cded,0xffbb88,0xf9aeb9,0xffda79,0x87d8be,0xabb5f1};
    constexpr Color seas[]={0x225899,0x24476a,0x087d89,0x5d51a2};
    auto sky=skies[rng()%6],water=seas[rng()%4];
    for(int i=0;i<50;i++){
        const bool sea=i>=39;
        auto c=sea?mix(0x86c9dc,water,(i-39)/10.):mix(sky,0xfff5ce,i/39.);
        page.rect(box.x,box.y+box.h*i/50.,box.w,box.h/50.+.1,c);
    }
    auto X=[&](double u){return box.x+u*box.w;};
    auto Y=[&](double v){return box.y+v*box.h;};
    for(double center:{0.,.5,1.}){
        double lastX=0,lastY=0;
        for(int j=-24;j<=24;++j){
            double t=j/24.,x=center+t*.25;
            if(x<0||x>1)continue;
            double y=.65-.54*(1-std::sqrt(1-t*t));
            if(center!=.5)y+=.10*(1-std::abs(t));
            if(lastX)page.line(lastX,lastY,X(x),Y(y),ink,.75);
            if(j%3==0)page.line(X(x),Y(y),X(x),Y(.77),ink,.32);
            lastX=X(x);lastY=Y(y);
        }
    }
    page.rect(X(0),Y(.755),box.w,1.8,ink);
    for(int sign:{-1,1}){
        double x=X(.5+.25*sign);
        page.rect(x-1.25,Y(.06),2.5,.94*box.h,ink);
        for(int i=1;i<8;i++)page.line(x,Y(i*.095),x,Y(i*.095+.032),white,.33);
        string dna="ACGT";std::shuffle(dna.begin(),dna.end(),rng);
        for(int i=0;i<4;i++)
            page.text(X(.5+sign*(.288+.038*i)),Y(.53+.053*i),dna.substr(i,1),std::min(3.4,box.h*.098),true);
        std::array<int,6> sites{0,1,2,3,4,5};
        std::shuffle(sites.begin(),sites.end(),rng);
        for(int j=0,n=2+int(rng()%4);j<n;j++){
            double u=X(.5+sign*(.31+.073*(sites[j]%3))),v=Y(.16+.19*(sites[j]/3)+(rng()%7)*.013);
            double a=std::min(box.w*.024,box.h*.091)*(.72+(rng()%5)*.09);
            for(int side:{-1,1}){
                page.line(u,v,u+side*a*.45,v-a*.45,ink,.65);
                page.line(u+side*a*.45,v-a*.45,u+side*a,v-a*.32,ink,.58);
            }
        }
    }
    page.text(X(.5),Y(.285),"BridgePRS 2",std::min(10.,box.h*.26),true,ink,.5,box.w*.405);
}
void table(Page& p,const Report& r,Box b){
    size_t n=r.studies.size(),base=r.target.empty()?0:1;
    vector<Labels> rows;
    auto row=[&](string title,auto item){
        Labels cells{title};
        for(const auto& s:r.studies)cells.push_back(item(s));
        rows.push_back(std::move(cells));
    };
    row("Population",[](const Study& s){return s.pop;});
    if(!r.baseTune.empty())row("Tuning",[&](const Study& s)->string{
        const auto& method=s.pop==r.target?r.targetTune:r.baseTune;
        if(method!="Individual")return method;
        return n>2&&b.w<450?"Individual\nLevel Data":"Individual Level Data";
    });
    auto unused=[&](const Study& s){return r.method=="Direct port"&&s.pop==r.target;};
    row("GWAS sample size",[&](const Study& s){return unused(s)?"Unused":s.n;});
    row(r.similarity=="-"?"GWAS SNPs":"GWAS SNPs\n(r = "+r.similarity+")",
        [&](const Study& s){return unused(s)?"Unused":s.count?countText(s.count):"-";});
    if(!r.scores.empty()){
        const auto& a=r.scores.front();
        if(!a.y.empty()){
            row("Validation",[&](const Study& s){return s.pop==r.target?
                r.trait+"   n = "+countText(a.y.size())+"\n("+(r.binary?"binary":"continuous")+")":"-";});
            row("Phenotype\nMean, SD / Min, max",[&](const Study& s){return s.pop==r.target?Summary(a.y).text():"-";});
        }
        const bool ports=!a.pop.empty();
        row(string(ports?"PRS by base":"PRS")+"\nMean, SD / Min, max",[&](const Study& s){
            for(const auto& score:r.scores)if((ports?score.pop:r.target)==s.pop)return Summary(score.x).text();
            return string("-");
        });
    }
    if(r.weightCount)row("SNP weights ("+countText(r.weightCount)+")\nr with GWAS",[](const Study& s){return s.r;});
    double head=b.w*(n<=2?.34:.275),cell=(b.w-head)/n;
    double dy=b.h/(rows.size()+1);
    p.rect(b.x,b.y,b.w,dy,0xf0f5f7);
    logo(p,{b.x,b.y,head,dy});
    if(base)p.text(b.x+head+cell/2,b.y+dy/2,"Target",11,true);
    if(n>base)p.text(b.x+head+(base+n)*cell/2,b.y+dy/2,"Base/Model",11,true);
    for(size_t i=0;i<rows.size();++i){
        auto y=b.y+(i+1.5)*dy;
        if(i%2==1)p.rect(b.x,y-dy/2,b.w,dy,0xf6f9fb);
        for(size_t j=0;j<=n;++j){
            auto lines=bridge::split(rows[i][j],'\n');
            double size=std::min(n>2?8.4:9.1,dy*.39);
            double cx=b.x+(j?head+cell*(j-.5):head*.5);
            for(size_t k=0;k<lines.size();k++)
                p.text(cx,y+(k-(lines.size()-1.)/2)*size*1.16,lines[k],size,i==0,ink,.5,(j?cell:head)-5);
        }
    }
    for(size_t j=0;j<=n;++j){
        double x=b.x+head+j*cell;
        p.line(x,b.y+(j>base&&j<n?dy:0),x,b.y+b.h,rule);
    }
    p.line(b.x,b.y,b.x,b.y+b.h,rule);
    for(size_t i=0;i<=rows.size()+1;++i)
        p.line(b.x,b.y+i*dy,b.x+b.w,b.y+i*dy,i==1?muted:rule);
}
double nice(double x){
    if(!(x>0))return 1;
    double f=std::pow(10.,std::floor(std::log10(x)));
    for(double k:{1.,2.,2.5,5.,10.})if(x<=k*f)return k*f;
    return 10*f;
}
string tick(double x,double step){
    if(std::abs(x)<step*1e-8)x=0;
    if(step<.0001||std::abs(x)>1e5){
        char buf[32];std::snprintf(buf,sizeof(buf),"%.2g",x);return buf;
    }
    int precision=0;
    for(;precision<6&&std::abs(step-std::round(step))>1e-8;++precision)step*=10;
    return fixed(x,precision);
}
struct Axis {
    double lo,hi,step;
    double part(double x)const{return (x-lo)/(hi-lo);}
    template<class F> void ticks(F draw)const{
        double first=std::ceil(lo/step-1e-8);
        for(int i=0;i<20;++i){
            double t=(first+i)*step;
            if(t>hi+step*1e-8)break;
            draw(t,tick(t,step));
        }
    }
};
Axis range(double lo,double hi,int ticks=4,double margin=.06){
    if(!(hi>lo)){double d=std::max(.01,std::abs(lo)*.05);lo-=d;hi+=d;}
    double pad=(hi-lo)*margin;
    return {lo-pad,hi+pad,nice((hi-lo)/ticks)};
}
void axis(Page& p,Box b,const Axis& scale,string label,bool binary=false){
    p.line(b.x,b.y+b.h,b.x+b.w,b.y+b.h,muted);
    p.line(b.x+b.w,b.y,b.x+b.w,b.y+b.h,muted);
    scale.ticks([&](double y,const string& text){
        if(binary&&y!=0&&y!=1)return;
        double v=b.y+b.h*(1-scale.part(y));
        p.line(b.x+b.w,v,b.x+b.w+2.5,v,muted);
        p.text(b.x+b.w+5,v,text,8,false,ink,0,31);
    });
    p.text(b.x+b.w+41,b.y+b.h/2,label,9,false,ink,.5,b.h+8,true);
}
void performance(Page& p,const Report& r,Box b){
    auto& a=r.estimates;
    double lo=0,hi=0;
    for(auto& e:a){
        lo=std::min({lo,e.val,e.lo}); hi=std::max({hi,e.val,e.hi});
    }
    if(!(hi>lo))hi=1;
    double pad=(hi-lo)*.20;
    Axis scale{lo<0?lo-pad:0.,hi+pad,nice((hi-lo)/4)};
    auto Y=[&](double v){return b.y+b.h*(1-scale.part(v));};
    p.text(b.x+b.w/2,b.y-13,"Model Performance",12,true);
    scale.ticks([&](double v,const string&){p.line(b.x,Y(v),b.x+b.w,Y(v),0xe1e9ee,.5);});
    double dx=b.w/a.size(),bar=std::min(62.,dx*.66),sum=0;
    for(size_t j=0;j<a.size();++j){
        const auto& e=a[j];
        double x=b.x+dx*(j+.5);
        auto block=[&](double start,double end,Color c){
            p.rect(x-bar/2,std::min(Y(start),Y(end)),bar,std::abs(Y(end)-Y(start)),c);
        };
        if(e.name=="Weighted"&&std::abs(sum-1)<1e-5){
            double last=0;
            for(size_t k=0;k<j;++k){
                double end=last+e.val*a[k].prob;
                block(last,end,colors[k%6]);last=end;
            }
        }else block(0,e.val,a.size()==1?0x10817c:colors[j%6]);
        sum+=e.prob;
        if(isfinite(e.lo)&&isfinite(e.hi)){
            p.line(x,Y(e.lo),x,Y(e.hi),ink,1.1);
            for(double v:{e.lo,e.hi})p.line(x-6,Y(v),x+6,Y(v),ink,1.1);
        }else p.text(x,Y(e.val)+(e.val<0?7:-7),fixed(e.val,4),8,true,ink,.5,dx-2);
        string name=e.name;
        if(!r.comparison&&a.size()>1){
            if(name=="Stage1")name="Stage 1 / Target only";
            else if(name=="Stage2")name=r.studies.size()>2?"Stage 2 / With priors":"Stage 2 / With prior";
            else if(name=="Stage1+2")name="Stages 1 + 2 / Combined";
            else if(name=="Weighted")name="Final / Weighted";
        }
        auto split=name.find(" / ");
        if(split==string::npos)p.text(x,b.y+b.h+10,name,8.6,false,ink,.5,dx-3);
        else{
            p.text(x,b.y+b.h+10,name.substr(0,split),9,false,ink,.5,dx-3);
            p.text(x,b.y+b.h+21,name.substr(split+3),9,true,ink,.5,dx-3);
        }
    }
    p.line(b.x,Y(0),b.x+b.w,Y(0));
    axis(p,b,scale,r.binary?(r.comparison?"AUC":"Nagelkerke R²"):"Adjusted R²");
}
double logistic(double v){return 1./(1.+std::exp(-std::clamp(v,-35.,35.)));}
// Two-parameter logistic fit for the display curve only. Model statistics
// come from binary_evaluation.tsv, never from the plotted approximation.
std::pair<double,double> fitCurve(const Score& s,const Summary& sx){
    double a=0,b=0;
    for(int k=0;k<40;++k){
        double h=0,j=0,l=0,u=0,v=0;
        for(size_t i=0;i<s.x.size();++i){
            const double z=(s.x[i]-sx.mean)/sx.sd,p=logistic(a+b*z),w=p*(1-p),d=s.y[i]-p;
            h+=w;j+=z*w;l+=z*z*w;u+=d;v+=z*d;
        }
        double det=h*l-j*j;
        if(!(det>1e-14))break;
        double da=(l*u-j*v)/det,db=(h*v-j*u)/det;
        a+=da;b+=db;
        if(std::abs(da)+std::abs(db)<1e-8)break;
    }
    return {a,b};
}
void validation(Page& p,const Score& s,Box b,bool binary,bool yLabels){
    Summary sx(s.x),sy(s.y);
    Axis xs=range(sx.lo,sx.hi,b.w<150?2:4,.09),ys=binary?Axis{-.13,1.13,1}:range(sy.lo,sy.hi);
    auto X=[&](double x){return b.w*xs.part(x);};
    auto Y=[&](double y){return b.h*(1-ys.part(y));};
    Dots points(b.w,b.h);
    for(size_t i=0;i<s.x.size();++i)points.add(X(s.x[i]),Y(s.y[i]),1.75,colors[0],binary?.24:.43);
    p.image(points,b.x,b.y,b.w,b.h);
    string name=s.pop.empty()?"PRS Predictions":s.pop;
    if(isfinite(s.r)&&sx.sd>0&&sy.sd>0&&s.x.size()>2){
        name+=binary?"   Nagelkerke R² = "+fixed(s.adjusted,3):"   R² = "+fixed(s.r*s.r,3);
        if(binary&&isfinite(s.auc)&&s.pop.empty())name+="   AUC = "+fixed(s.auc,3);
        double a=sy.mean,slope=s.r*sy.sd;
        if(binary){auto fit=fitCurve(s,sx);a=fit.first;slope=fit.second;}
        double px=0,py=0;
        for(int i=0;i<=160;++i){
            double x=sx.lo+(sx.hi-sx.lo)*i/160.;
            double y=a+slope*(x-sx.mean)/sx.sd;
            double u=b.x+X(x),v=b.y+Y(binary?logistic(y):std::clamp(y,ys.lo,ys.hi));
            if(i)p.line(px,py,u,v,0xad2538,1.55);
            px=u;py=v;
        }
    }
    p.text(b.x+b.w/2,b.y-12,name,10.5,true,ink,.5,b.w-1);
    xs.ticks([&](double x,const string& text){
        double u=b.x+X(x);
        p.line(u,b.y+b.h,u,b.y+b.h+2,muted);p.text(u,b.y+b.h+9,text,8,false,ink,.5,b.w/3.5);
    });
    p.text(b.x+b.w/2,b.y+b.h+21,"PRS",9);
    if(yLabels)axis(p,b,ys,"Phenotype",binary);
    else p.line(b.x,b.y+b.h,b.x+b.w,b.y+b.h,muted);
}
void manhattan(Page& p,const Report& r,const vector<const Study*>& group,bool target,Box box){
    double length=0,top=1;
    std::map<int,double> start;
    for(auto [chr,n]:r.lengths){start[chr]=length;length+=n+6e6;}
    for(auto study:group)for(auto& [k,points]:study->points)
        for(auto v:points)top=std::max(top,v.logp);
    Axis ys{0,top*1.07,std::max(1.,nice(top/4))};
    auto X=[&](double pos){return 2.+(box.w-4.)*pos/length;};
    bool many=group.size()>1;
    string title=string("Manhattan Plot: ")+(target?"Target":"Base")+" GWAS";
    if(!many)title+=" ("+group.front()->pop+")";
    p.text(box.x+box.w/2,box.y-13,title,12,true,ink,.5,box.w*.56);
    Dots cloud(box.w,box.h);
    for(size_t i=0;i<group.size();++i){
        if(many){
            double dx=box.w*.225/group.size(),u=box.x+box.w-dx*(group.size()-i);
            p.rect(u,box.y-16,6,6,colors[i%6]);
            p.text(u+9,box.y-13,group[i]->pop,8,true,ink,0,dx-11);
        }
        size_t index=0;
        for(auto& [chr,points]:group[i]->points){
            auto color=colors[(many?i:index++)%6];
            for(auto v:points)cloud.add(X(start[chr]+v.bp),box.h*(1-ys.part(v.logp)),many?1.33:1.52,color,many?.56:.88);
        }
    }
    p.image(cloud,box.x,box.y,box.w,box.h);
    axis(p,box,ys,"-log10 P");
    double prev=-100,prevY=0;
    for(auto [chr,n]:r.lengths){
        double u=box.x+X(start[chr]+n/2);
        double y=box.y+box.h;
        double shift=u-prev<12&&prevY==0?7.5:0;
        p.line(u,y,u,y+2+shift,muted,.55);
        p.text(u,y+9+shift,std::to_string(chr),7.8,false,ink);
        prev=u;prevY=shift;
    }
}
void draw(Page& p,const Report& r){
    if(r.comparison){
        logo(p,{36,24,148,50});
        p.text(432,50,"BridgePRS 2    Method comparison",16,true);
        performance(p,r,{40,130,648,480});
        p.text(364,657,"Base / Target",11,true);
        return;
    }
    p.text(width/2,24,"BridgePRS 2    "+r.method+" Analysis",16,true);
    vector<const Study*> target,bases;
    for(auto& s:r.studies)if(s.count)(s.pop==r.target?target:bases).push_back(&s);
    int ng=int(!target.empty())+int(!bases.empty());
    bool valid=!r.scores.empty()&&!r.scores[0].y.empty();
    double end=ng?340:656;
    double split=r.studies.size()>2?415:382;
    if(valid){
        table(p,r,{29,52,split-42,end-52});
        bool bars=!r.estimates.empty();
        double mid=52+(end-52)*.5;
        if(bars)performance(p,r,{split+13,70,674-split,mid-97});
        double left=split+13,top=bars?mid+25:75;
        size_t count=r.scores.size();
        double w=(674-split-18*(count-1))/count;
        for(size_t i=0;i<count;++i)
            validation(p,r.scores[i],{left+i*(w+18),top,w,end-top-22},r.binary,i+1==count);
    }else{
        table(p,r,{65,58,626,std::min(end-62,250.)});
        if(!ng)p.text(width/2,362,"No validation phenotypes or GWAS positions available.",12);
    }
    if(ng){
        double y=375,step=340./ng;
        for(const auto* group:{&target,&bases})if(!group->empty()){
            manhattan(p,r,*group,group==&target,{32,y,658,step-47});
            y+=step;
        }
        p.text(361,705,"Chromosome",9);
    }
}
bool tutorialDir(const fs::path& run){
    string name=run.parent_path().filename().string();
    return run.filename()=="target"&&(name=="demo"||(starts(name,"demo-")&&name.size()>5&&
        name.find_first_not_of("0123456789",5)==string::npos))&&
        (fs::is_regular_file(run.parent_path()/"base/base-model.config")||fs::is_regular_file(run.parent_path()/".tutorial"));
}
} // namespace
fs::path write(const fs::path& run,const fs::path& output,bool comparisonOnly,std::size_t tutorialScores,bool finishingRun){
    // Keep the path displayed by the pipeline even when tests/ is a symlink.
    auto root=finishingRun?fs::absolute(run):fs::canonical(run);
    if(run_folder::container(root))root/="results";
    auto report=load(root,comparisonOnly,finishingRun);
    if(tutorialScores){
        check(report.scores.size()==tutorialScores,"Missing tutorial validation scores");
        for(const auto& score:report.scores)
            check(!score.y.empty()&&score.y.size()==score.x.size(),"No readable tutorial validation scores");
    }
    Page page;
    draw(page,report);
    auto bytes=page.pdf();
    const auto dir=output.empty()?(tutorialDir(root)?root.parent_path():run_folder::reportDirectory(root)):output;
    const string stem="BridgePRS-2_run";
    fs::create_directories(dir);
    for(size_t i=0;;++i){
        auto file=dir/(stem+(i?"_"+std::to_string(i):string())+".pdf");
        // Exclusive creation also protects previous reports during concurrent replots.
        auto fp=std::fopen(file.string().c_str(),"wbx");
        if(!fp&&errno==EEXIST)continue;
        if(!fp)throw std::runtime_error("Cannot create "+file.string()+": "+std::strerror(errno));
        bool ok=std::fwrite(bytes.data(),1,bytes.size(),fp)==bytes.size();
        if(std::fclose(fp)!=0||!ok){
            std::error_code ec;fs::remove(file,ec);
            throw std::runtime_error("Failed writing "+file.string());
        }
        return file;
    }
}
int cli(int argc,char** argv)try{
    fs::path run,out;
    bool comparison=false;
    for(int i=0;i<argc;++i){
        string arg=argv[i];
        if(arg=="--out"||arg=="-o"){
            check(++i<argc&&out.empty(),"Use --out DIR once");out=argv[i];
        }else if(arg=="--comparison-only")comparison=true;
        else if(!arg.empty()&&arg[0]!='-'&&run.empty())run=arg;
        else throw std::runtime_error("Use tools plot RUN [--out DIR] [--comparison-only]");
    }
    check(!run.empty(),"Supply a completed run folder");
    auto path=write(run,out,comparison);
    std::cout<<path.string()<<'\n';
    return 0;
}catch(const std::exception& e){
    std::cerr<<"tools plot: "<<e.what()<<'\n';
    return 1;
}
} // namespace plotting
