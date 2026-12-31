#pragma once
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
namespace bridge {
class Rrng {
 uint32_t mt[624];int i=624;
 public:
 explicit Rrng(uint32_t seed){for(int j=0;j<50;j++)seed=69069u*seed+1;seed=69069u*seed+1;for(auto&v:mt){seed=69069u*seed+1;v=seed;}}
 double uniform(){if(i==624){for(int j=0;j<624;j++){uint32_t y=(mt[j]&0x80000000u)|(mt[(j+1)%624]&0x7fffffffu);mt[j]=mt[(j+397)%624]^(y>>1)^((y&1)?0x9908b0dfu:0);}i=0;}uint32_t y=mt[i++];y^=y>>11;y^=(y<<7)&0x9d2c5680u;y^=(y<<15)&0xefc60000u;y^=y>>18;double v=y*0x1p-32;return v==0?0.5*0x1p-32:v;}
 int sample_index(int n){int bits=std::ceil(std::log2((double)n));uint64_t v;do{v=0;for(int j=0;j<=bits;j+=16)v=65536*v+(uint64_t)std::floor(uniform()*65536);v&=(uint64_t(1)<<bits)-1;}while(v>=uint64_t(n));return v;}
 std::vector<int> permutation(int n){std::vector<int>x(n),r(n);for(int j=0;j<n;j++)x[j]=j;for(int j=0;j<n;j++){int k=sample_index(n-j);r[j]=x[k];x[k]=x[n-j-1];}return r;}
};
}
