#pragma once
// Small, single-page PDF writer. Text and paths remain vector objects. Dense
// scatter plots use a fixed-size RGB layer so file size is independent of N.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <zlib.h>

namespace plotting {
using std::string;
using std::vector;
using Color=unsigned;
constexpr Color ink=0x152f43, muted=0x496275, rule=0xb9cbd5, white=0xffffff;
constexpr double width=756, height=720;
inline Color mix(Color a,Color b,double f){
    Color c=0;
    for(int shift:{0,8,16})
        c|=unsigned(std::lround(((a>>shift)&255)*(1-f)+((b>>shift)&255)*f))<<shift;
    return c;
}
struct Dots {
    static constexpr int scale=4;
    int w,h;
    string pixels;
    Dots(double dx,double dy):w(int(std::ceil(dx*scale))),h(int(std::ceil(dy*scale))),
        pixels(size_t(w)*h*3,char(255)){}
    void add(double x,double y,double radius,Color color,double opacity){
        x*=scale; y*=scale; radius*=scale;
        int left=std::max(0,int(x-radius-1)),right=std::min(w,int(x+radius+2));
        for(int j=std::max(0,int(y-radius-1));j<std::min(h,int(y+radius+2));++j){
            for(int i=left;i<right;++i){
                double dx=i+.5-x,dy=j+.5-y;
                double d=dx*dx+dy*dy;
                if(d>(radius+.5)*(radius+.5))continue;
                double f=opacity*std::min(1.,radius+.5-std::sqrt(d));
                auto p=reinterpret_cast<unsigned char*>(&pixels[3*(j*w+i)]);
                for(int k=0;k<3;++k)
                    p[k]=static_cast<unsigned char>(p[k]*(1-f)+((color>>(16-8*k))&255)*f+.5);
            }
        }
    }
};

class Page {
    // PDF standard fonts, WinAnsi encoding. Escape syntax even in user labels.
    static string encoded(const string& s){
        string result;
        for(size_t i=0;i<s.size();){
            unsigned char c=s[i++];
            if(c<128)result+=c<32?' ':c;
            else if((c==194||c==195)&&i<s.size()&&(s[i]&192)==128){
                unsigned code=((c&31)<<6)|(s[i++]&63);
                result+=code<160?'?':char(code);
            }else{
                while(i<s.size()&&(s[i]&192)==128)++i;
                result+='?';
            }
        }
        return result;
    }
    static double textWidth(const string& s,bool bold){
        // Approximate widths in em for centering and bounding long labels.
        double total=0;
        for(unsigned char c:s){
            if(string(" ilI.,:;'|!").find(c)!=string::npos)total+=.27;
            else if(string("WMmw@%").find(c)!=string::npos)total+=.86;
            else if(string("()-frt/").find(c)!=string::npos)total+=.35;
            else if(c>='A'&&c<='Z')total+=.685;
            else if(c>=48&&c<=57)total+=.556;
            else total+=bold?.57:.518;
        }
        return total;
    }
    static string stream(const string& data,const string& extra=""){
        uLongf length=compressBound(uLong(data.size()));
        string bytes(length,0);
        if(compress2(reinterpret_cast<Bytef*>(&bytes[0]),&length,
            reinterpret_cast<const Bytef*>(data.data()),uLong(data.size()),5)!=Z_OK)
            throw std::runtime_error("PDF compression failed");
        bytes.resize(length);
        return "<< "+extra+" /Length "+std::to_string(length)+" /Filter /FlateDecode >>\nstream\n"+bytes+"\nendstream";
    }
    std::ostringstream pen;
    vector<string> images;
    void color(Color c,bool stroke=false){
        for(int n:{16,8,0})pen<<((c>>n)&255)/255.<<' ';
        pen<<(stroke?"RG ":"rg ");
    }
public:
    Page(){pen.imbue(std::locale::classic());pen<<std::fixed<<std::setprecision(3)<<"1 J 1 j\n";}
    void rect(double x,double y,double w,double h,Color c){
        color(c); pen<<x<<' '<<height-y-h<<' '<<w<<' '<<h<<" re f\n";
    }
    void line(double x,double y,double u,double v,Color c=ink,double size=.7){
        color(c,true);pen<<size<<" w "<<x<<' '<<height-y<<" m "<<u<<' '<<height-v<<" l S\n";
    }
    // Coordinates from the top left in points. Alignment is 0, .5 or 1.
    void text(double x,double y,string s,double size=9,bool bold=false,Color c=ink,
              double align=.5,double maxWidth=1000,bool vertical=false){
        s=encoded(s);
        const double em=textWidth(s,bold);
        if(em==0)return;
        size=std::min(size,maxWidth/em);
        double left=-align*size*em,base=-.34*size;
        color(c);
        pen<<"BT /"<<(bold?"FB":"FR")<<' '<<size<<" Tf ";
        if(vertical)pen<<"0 1 -1 0 "<<x-base<<' '<<height-y+left;
        else pen<<"1 0 0 1 "<<x+left<<' '<<height-y+base;
        pen<<" Tm (";
        for(char ch:s){
            if(ch=='('||ch==')'||ch=='\\')pen<<'\\';
            pen<<ch;
        }
        pen<<") Tj ET\n";
    }
    void image(const Dots& d,double x,double y,double dx,double dy){
        images.push_back(stream(d.pixels,"/Type /XObject /Subtype /Image /ColorSpace /DeviceRGB /BitsPerComponent 8 /Width "+
           std::to_string(d.w)+" /Height "+std::to_string(d.h)));
        pen<<"q "<<dx<<" 0 0 "<<dy<<' '<<x<<' '<<height-y-dy<<" cm /I"<<images.size()<<" Do Q\n";
    }
    string pdf()const{
        string resources="/Font << /FR 4 0 R /FB 5 0 R >> /XObject <<";
        for(size_t i=0;i<images.size();++i)
            resources+=" /I"+std::to_string(i+1)+" "+std::to_string(i+6)+" 0 R";
        resources+=" >>";
        vector<string> objects={
            "<< /Type /Catalog /Pages 2 0 R >>",
            "<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
            "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 756 720] /Resources << "+resources+
                " >> /Contents "+std::to_string(6+images.size())+" 0 R >>",
            "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>",
            "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>"};
        objects.insert(objects.end(),images.begin(),images.end());
        objects.push_back(stream(pen.str()));
        std::ostringstream out;
        out.imbue(std::locale::classic());
        out<<"%PDF-1.4\n%\xE2\xE3\xCF\xD3\n";
        vector<std::streamoff> offsets;
        for(const auto& object:objects){
            offsets.push_back(out.tellp());
            out<<offsets.size()<<" 0 obj\n"<<object<<"\nendobj\n";
        }
        auto pos=out.tellp();
        out<<"xref\n0 "<<objects.size()+1<<"\n0000000000 65535 f \n";
        for(auto offset:offsets)out<<std::setw(10)<<std::setfill('0')<<offset<<" 00000 n \n";
        out<<"trailer\n<< /Size "<<objects.size()+1<<" /Root 1 0 R >>\nstartxref\n"<<pos<<"\n%%EOF\n";
        return out.str();
    }
};
}
