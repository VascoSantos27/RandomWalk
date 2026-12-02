#include "Rwalk1D.h"
#include "TCanvas.h"
#include "TROOT.h"
#include "TMultiGraph.h"
#include "TAxis.h"
#include "TRandom3.h"
#include <iostream>

//Constructor
Rwalk1D::Rwalk1D(int N=1, int Ns=1000, double x=0., double dt=1, double dx=1): Np(N), Nsteps(Ns), x0(x), dt(dt), dx(dx){;}

//Destructor
Rwalk1D::~Rwalk1D(){;}

//Run simulation
void Rwalk1D::Run()
{
  //Set initial position
  for(int i=0; i<Np; i++)
  {
    mT[i].push_back(x0);
  }

  //Generate path
  TRandom *gRandom = new TRandom3(time(NULL));
  for(int p=0; p<Np; p++) //For each particle
  {
    for(int i=1; i<=Nsteps; i++) //Make all steps
    {
      if(((int)round(gRandom->Uniform(1))) % 2 == 0) //true=Move backward; false=Move forward; if below 0.5, the first term is 0 otherwise it's 1
      {
        mT[p].push_back(mT[p][i-1] - dx);
      }
      else
      {
        mT[p].push_back(mT[p][i-1] + dx);
      }
    }
  }
}

//Draw trajectories
void Rwalk1D::Draw_Trajectories()
{
    vector<int> id = {50, 111, 252}; //Particles wanted

    //Make time vector to draw graph
    vector<double> t;
    t.push_back(0.00);
    for(int i=0;i<Nsteps; i++)
    {
      t.push_back(t.back()+dt);
    }

    //Make graph
    TCanvas *c1 = new TCanvas("Trajetória", "Trajetória das particulas", 0, 0, 1280, 720);

    TMultiGraph* graph = new TMultiGraph();

    graph->SetTitle("Trajetoria das particulas");

    vector<TGraph*> traj; //Guardar os graficos das trajetorias das varias particulas

    for(int p = 0;p<3; p++)
    {
      traj.push_back(new TGraph());

      traj[p]->SetLineColor(p+1);
      traj[p]->SetLineWidth(2);
      for (int i = 0;i<Nsteps; i++)
      {
        traj[p]->SetPoint(i, t[i], GetTrajectory(id[p]-1)[i]);
      }
      graph->Add(traj[p]);
    }

    graph->GetXaxis()->SetTitle("tempo");
    graph->GetYaxis()->SetTitle("x");
    graph->Draw("AL");

    c1->Print("./bin/trab02_a_particles.pdf");
}

void Rwalk1D::Draw_AvgPos()
{
    TCanvas *c1 = new TCanvas("h1", "Trajetória das particulas", 0, 0, 1280, 720);
    TH1* hist150 = new TH1D("Histograma", "Posicao das particulas", 120, -60.0, 60.0);
    TH1* hist750 = new TH1D("hist2", "Posicao das particulas", 120, -60.0, 60.0);

    //Posição media após 200 passos
    double pos200 = 0.0; //Var aux para guardar posição final após 200 steps
    double pos750 = 0.0; //Var aux para guardar posição final após 200 steps

    for(int p = 0;p<Np; p++)
    {
      pos200 += GetTrajectory(p)[199];
      pos750 += GetTrajectory(p)[749];
      hist150->Fill(GetTrajectory(p)[149]);
      hist750->Fill(GetTrajectory(p)[749]);
    }
    cout << "\nA posição média das 1000 particulas após 200 passos é " << pos200/Np << "." << endl;
    cout << "A posição média das 1000 particulas após 750 passos é " << pos750/Np << ".\n\n";

    //Histogramas
    hist150->GetXaxis()->SetTitle("x");
    hist150->GetYaxis()->SetTitle("Numero de particulas");
    hist150->SetLineColor(kRed+1);
    hist150->SetFillColorAlpha(kRed+1, 0.1);
    hist150->Draw();
    c1->Update();

    hist750->SetLineColor(kBlue+1);
    hist750->SetFillColorAlpha(kBlue+1, 0.1);
    hist750->Draw("same");

    c1->Print("./bin/trab02_c_histograms.pdf");
}

vector<double> Rwalk1D::GetMedSqTraj(){

  vector<double> sq;
  double sum=0,med=0;

  sq.push_back(x0);

  for(int j=0;j<Nsteps;j++)
  {
    for(int i=0;i<Np;i++)
    {
      sum+=mT[i][j]*mT[i][j];
    }
    med=sum/Np;
    sq.push_back(med);
    sum=0;
  }
  return sq;
}

vector<double> Rwalk1D::GetTimeInstant()
{
    vector<double> t;
    t.push_back(0.00);
    for(int i=0;i<Nsteps; i++)
    {
      t.push_back(t.back()+dt);
    }
    return t;
}

void Rwalk1D::Draw_QuadraticTraj()
{
    double AvgXSum;
    //Make time vector to draw graph
    vector<double> t;
    t.push_back(0.00);
    for(int i=0;i<Nsteps; i++)
    {
      t.push_back(t.back()+dt);
    }

    //Make graph
    TCanvas *c1 = new TCanvas("QuadTraj", "Trajetória das particulas", 0, 0, 1280, 720);
    TGraph* graph = new TGraph();

    graph->SetTitle("Valor quadratico medio da posicao das particulas");

    graph->SetLineWidth(2);
    graph->SetLineColor(kRed);

    for(int i=0; i<Nsteps; i++)
    {
        AvgXSum=0;
        for(int p = 0;p<Np; p++)
        {
            AvgXSum += GetTrajectory(p)[i]*GetTrajectory(p)[i];
        }

        graph->SetPoint(i, t[i], AvgXSum/Np);
    }

    graph->GetXaxis()->SetTitle("tempo");
    graph->GetYaxis()->SetTitle("x medio quadratico");
    graph->Draw("AL");

    c1->Print("./bin/trab02_d_quadratic.pdf");

    QuadraticTrajGr = graph;
}

const vector<double>& Rwalk1D::GetTrajectory(int n=1)
{
  return mT[n];
}

double Rwalk1D::GetTimeStep()
{
  return dt;
}

double Rwalk1D::GetSpaceStep()
{
  return dx;
}
