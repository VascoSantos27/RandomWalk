#include <iostream>
#include "../src/Rwalk1D.h"
#include "../src/Rfit.h"
#include "TCanvas.h"
#include "TH1D.h"
#include <functional>

#define NSTEPS 800      //Number of steps for drawing the graph
#define NP     1000     //Number of particles for drawing the graph
#define X0     0.0      //Initial position
#define EPS    0.01     //Epsilon

int main()
{
    Rwalk1D sim1(NP, NSTEPS, X0, 1., 1.);
    sim1.Run();

    //Alinea a
    sim1.Draw_Trajectories();

    //Alineas b e c
    sim1.Draw_AvgPos();

    //Alinea d
    sim1.Draw_QuadraticTraj();

    //Alinea e
    vector<double> MedSq = sim1.GetMedSqTraj();
    vector<double> time = sim1.GetTimeInstant();

    function<double(double,double,double)> f=[=](double x,double a,double b){return a*x+b;};
    Rfit fit(MedSq, time, f);
    //fit.Draw();
    fit.GradMin(EPS);
    fit.MinPenalty(EPS);




}
