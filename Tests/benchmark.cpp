#include "ArborGraph.h"
#include "Mesh.h"
#include "Fitter.h"
#include <cstdio>
#include <chrono>
using namespace arbor;
int main(){
  const double fs=48000.0; const int N=48000;
  Rng rng(21u); std::vector<float> target((size_t)N); float lp=0;
  for(int n=0;n<N;++n){ float x=rng.normal(); lp+=0.25f*(x-lp);
    target[n]=lp*std::pow(10.0f,-3.0f*n/(float)(fs*1.4)); }
  for(int t : {311,733,1201,1873,2999,4211}) target[t]+= (t%2? -0.7f:0.9f);
  for(int cells : {80,160,260}){
    ArborGraph gr; gr.grow(cells,0.45f,1.0f,3u);
    Mesh mesh; mesh.build(gr,fs,4,4);
    FitOptions o; o.iterations=150; ;
    Fitter f; auto t0=std::chrono::steady_clock::now();
    auto rep=f.fit(mesh,target,fs,o);
    double s=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    printf("cells %3d  edges %3d  params %3d  fit %6.2f s (%.0f ms/iter)  loss %.4f -> %.4f (%.0f%%)\n",
      cells,mesh.numEdges(),mesh.numParams(),s,1000*s/rep.iterations,rep.initialLoss,rep.finalLoss,
      100*(1-rep.finalLoss/rep.initialLoss));
  }
  // realtime cost
  ArborGraph gr; gr.grow(160,0.45f,1.0f,3u);
  Mesh mesh; mesh.build(gr,fs,4,4); mesh.setDecay(2.0f,0.8f); mesh.setParams(mesh.defaultParams());
  std::vector<float> in(512,0.f), oL(512), oR(512); in[0]=1;
  auto t0=std::chrono::steady_clock::now();
  int blocks=(int)(fs*10/512);
  for(int b=0;b<blocks;++b) mesh.processStereo(in.data(),in.data(),oL.data(),oR.data(),512);
  double s=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
  printf("realtime: %d edges, 10 s of stereo audio in %.3f s => %.1fx realtime on one core\n",
     mesh.numEdges(), s, 10.0/s);
}
