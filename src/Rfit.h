#ifndef __Rfit__
#define __Rfit__

#include <iostream>
#include <cstdlib>
#include <vector>
#include <utility>
#include <functional>

#include "TGraph.h"
#include "TF1.h"
#include "TF2.h"
#include "TROOT.h"
#include "TCanvas.h"
using namespace std;

class Rfit{
    public:
        Rfit(vector<double> y, // <x^2> values
            vector<double> x, // time values (t=0,1,2,3,...)
            function<double(double,double,double)> f // model function f(x,a,b)
        );
        pair<double,double> GradMin (double eps);
        pair<double, double> MinPenalty(double eps);

        //Draws
        void Draw();
        void Draw_convergencia();

        //Calc
        double gradX(double, double);
        double gradY(double, double);
    private:

        vector<double> y; // valores de <x^2>
        vector<double> x; // valores de tempo (t=0,1,2,3,...)
        int n_steps; //Number of steps
        // model function f(x,a,b)
        function<double(double,double,double)> f;
        // objective function E(a,b)
        function<double(double,double)> E;

};
#endif
