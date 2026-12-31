#pragma once

// Original BridgePRS-2 banner in logical pixels. Quadratic splines join
// the control-point midpoints, as in the original desktop canvas.
namespace gui {
constexpr int bannerHeight=58;
struct BridgePoint { double x,y; };
template<class Stroke> void drawBridge(Stroke stroke) {
    auto line=[&](int x1,int y1,int x2,int y2,int width){
        BridgePoint points[]={{double(x1),double(y1)},{double(x2),double(y2)}};
        stroke(points,2,width,false);
    };
    auto curve=[&](const BridgePoint* p,int n,int steps,bool water){
        BridgePoint points[101];
        int count=1;
        points[0]=p[0];
        for(int i=1;i<n-1;++i){
            const auto a=points[count-1], b=p[i];
            const auto c=i==n-2?p[i+1]:BridgePoint{(b.x+p[i+1].x)/2,(b.y+p[i+1].y)/2};
            for(int j=1;j<=steps;++j) {
                const double t=double(j)/steps,u=1-t;
                points[count++]={u*u*a.x+2*t*u*b.x+t*t*c.x,u*u*a.y+2*t*u*b.y+t*t*c.y};
            }
        }
        stroke(points,count,2,water);
    };
    line(26,7,26,38,3);line(74,7,74,38,3);
    const BridgePoint cables[]={{2,29},{26,10},{50,32},{74,10},{98,29}};
    curve(cables,5,20,false);
    line(1,29,99,29,2);
    const BridgePoint waves[]={{2,40},{18,37},{34,40},{50,37},{66,40},{82,37},{98,40}};
    curve(waves,7,12,true);
}
}
