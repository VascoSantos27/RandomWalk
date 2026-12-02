#ifndef __Rwalk1D__
#define  __Rwalk1D__

#include <vector>
#include <map>
#include "TH1D.h"
#include "TGraph.h"
using namespace std;

class Rwalk1D{
public: //N-number os particles; Nsteps=Number of steps; x=x_i; dt/dx-time and space steps
  Rwalk1D(int N, int Nsteps, double x, double dt, double dx);  //Uma vez que as probabilidades são 1/2 geramos um numero aleatório e vemos se é par ou impar)
  ~Rwalk1D();

  //Simulation
  void Run();

  //Calculation methods
  vector<double> GetMedSqTraj();
  vector<double> GetTimeInstant();

  //Draw methods
  void Draw_Trajectories();             //Trajectories of the particles
  void Draw_AvgPos();                   //Histograms of the average position after n steps
  void Draw_QuadraticTraj();            //Average quadratic value / t

  //Getters
  const vector<double>& GetTrajectory(int); //Particle number
  double GetTimeStep();
  double GetSpaceStep();

private:
  double x0;                        //Initial coordinate
  int Np, Nsteps;                   //Number of particles and number of steps

  double dt, dx;                    //Time and space step

  map<int, vector<double> > mT;     //Store trajectories
  map<int, vector<TH1D*> >  mH;     //Store histograms
  TGraph* QuadraticTrajGr;          //Store Quadratic Trajectory graph
};


#endif
