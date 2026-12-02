#include "Rfit.h"
#include "TF2.h"
#include "TAxis.h"
#include "TCanvas.h"
#include "TROOT.h"

using namespace std;

//constructor
Rfit::Rfit(vector<double> y_,vector<double> x_, function<double(double,double,double)> f_): y(y_), x(x_), f(f_)
{
    E=[=](double a,double b)
    {
        double sum=0.;
        n_steps=y.size();

        for(int i=0; i<n_steps; i++)
        {
            sum+=(y[i]-a*x[i]-b)*(y[i]-a*x[i]-b);
        }
        return sum;
    };
}

double Rfit::gradX(double a, double b)
{
    double sum=0;
    for(int i=0;i<x.size();i++)
    {
        sum+=(-2)*x[i]*(y[i]-a*x[i]-b);
    }
    return sum/x.size();
}

double Rfit::gradY(double a, double b)
{
    double sum=0;
    for(int i=0;i<y.size();i++)
    {
        sum+=(-2)*(y[i]-a*x[i]-b);
    }
    return sum/y.size();
}

pair<double,double> Rfit::GradMin(double eps=0.01)
{
    TCanvas *c1 = new TCanvas("Convergencia", "Convergencia", 0, 0, 1280, 720);
    TGraph* graph = new TGraph();
    graph->SetTitle("Convergencia da funcao objetiva.");
    graph->SetLineWidth(2);
    graph->SetLineColor(kRed);

    double a=1., b=0., ep, it=0;
    do
    {
        graph->SetPoint(it, it, E(a, b));
        ep = E(a, b);
        a-=eps*(gradX(a, b)/sqrt(gradX(a, b)*gradX(a, b)+gradY(a, b)*gradY(a, b)));
        b-=eps*(gradX(a, b)/sqrt(gradX(a, b)*gradX(a, b))+gradY(a, b)*gradY(a, b));
        it++;
    }
    while((E(a, b)-ep)/ep < 0.001);

    cout << "\nOs (a, b) otimizados são (a, b)=("<<a<<", "<<b<<")\n";
    cout << "Foram utilizadas " << it << " iterações.\n";
    cout << "Foi utilizado um epsilon de " << eps << endl << endl;

    graph->GetXaxis()->SetTitle("iteracoes");
    graph->GetYaxis()->SetTitle("Valor da funcao objetiva");
    graph->Draw("AL");

    c1->Print("./bin/trab02_e_convergencia.pdf");

    return make_pair(a,b);
}

pair<double,double> Rfit::MinPenalty(double eps=0.01)
{
    double a=1., b=0., ep, it=0;
    do
    {
        ep = E(a, b)+10*b*b;
        a-=eps*(gradX(a, b)/sqrt(gradX(a, b)*gradX(a, b)+gradY(a, b)*gradY(a, b)));
        b-=eps*(gradX(a, b)/sqrt(gradX(a, b)*gradX(a, b))+gradY(a, b)*gradY(a, b));
        it++;
    }
    while((E(a, b)+10*b*b-ep)/ep < 0.001);

    cout << "\nOs (a, b) otimizados com penalty são (a, b)=("<<a<<", "<<b<<")\n\n\n";

    return make_pair(a,b);
}


void Rfit::Draw(){

        auto *c1 = new TCanvas("c1","Funcao Custo", 0,0,800,800);
        TF2 *f = new TF2("f",[=](double *a, double *b){double n_steps=y.size();double sum=0;for(int i=0;i<n_steps;i++){sum+=((y[i]-a[0]*x[i]-b[0])*(y[i]-a[0]*x[i]-b[0]));}return sum/n_steps;},-0.5,2.,-30.,30.,1,2);
        /*
        Este código apenas permite variar o primeiro double*. Por isso, naturalmente, o gráfico "trab02_e_objectiva_nivel.pdf"
        não vai demostrar qualquer dependência em b e, por consequência, no gráfico em 3D tbm acontece issi. Reparámos que ao trocar.
        Tentámos resolver o problema utilizando um método, em vez de uma lambda function. Contudo, apontava um erro o segundo
        argumento da TF2 não ser uma static function.
        */

        /*
        Para estimar os valores do intervalo das variáveis a e b a usar no gráfico, fizemos 50 testes e verificámos que os
        valores de a variam entre 0.85 e 1.15 e adicionamos uma margem, para b obtiveram-se valores  entre -20 a 20 com alguns
        outliers a passarem este valor mas sem ultrapassar |30|.
        */
        f->SetMarkerStyle(8);
        f->SetMarkerColor(kRed);
        f->SetMarkerSize(1);
        f->SetTitle(" ");
        f->GetYaxis()->SetTitle("b");
        f->GetXaxis()->SetTitle("a");
        f->Draw();
        c1->SetGrid();
        c1->Update();
        c1->Modified();
        c1->Print("./trab02_e_objectiva_nivel.pdf");
        auto *c2 = new TCanvas("c2","Funcao Custo", 0,0,1600,1600);
        f->Draw("surf1");
        c2->Print("./trab02_e_objectiva_nivel_surf1.pdf");

    }
