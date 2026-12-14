#include <iostream>
#include <iomanip>
#include <cmath>
#include <fstream>

using namespace std;

void RK4Step(double t, double *Y, void (*RHSFunc)(double t, double *Y, double *R),
             double h, int neq);
void RHSfunc(double r, double *Y,double *R);             

int main(){
    cout << setprecision(7);
    cout << setiosflags ( ios:: scientific);
    ofstream fdata;
    fdata.open("rotating_disk.dat");
    fdata <<setprecision(8);
    fdata <<setiosflags(ios:: scientific);
    int neq = 3;
    double Y[neq];
    double r =0.0;
    int nstep =  40; 
    double dr = (5-0)/(double) nstep;
    double v0 = 0.,g0 = 0.,p0 = 0.6;
    Y[0] = v0,Y[1] = g0,Y[2] = p0;
    double eps;
    double pold; 
    fdata<<r<<" "<<Y[0]<<"  "<<Y[1]<<"  "<<Y[2]<<endl;
    cout<<"N"<<"        "<<"error"<<endl;
    while(nstep<5120){
        pold = Y[2];
        for(int i =0;i<nstep;i++){
            RK4Step(r,Y,RHSfunc,dr,neq);
            r+=dr;
        }
        eps = fabs(Y[2] -pold);
        nstep *=2;
        cout<<nstep<<"      "<<eps<<endl;

    }
    r =0.;
    Y[0] = v0, Y[1] = g0,Y[2] = p0;
    dr = (5-0)/(double)160;
    for(int i =0;i<160;i++){
        RK4Step(r,Y,RHSfunc,dr,neq);
        r+=dr;
        fdata<<r<<" "<<Y[0]<<"  "<<Y[1]<<"  "<<Y[2]<<endl;
    }


    return 0;
}

void RHSfunc(double r, double *Y,double *R){
    double b = 0.5;
    double omega = 2*(1-(r*r)/(b*b))*exp(-((r*r)/b*b));
    double rho = 2/((1+r*r)*(1+r*r));
    if(r<1e-8){
        R[0] = omega -1+(r*r)/(b*b);
        R[1] = rho -1 + r*r;
        R[2] = rho*Y[0]*(1-(r*r)/(b*b)-Y[3]);
    } 
    else{
        R[0] = omega -(Y[0]/r);
        R[1] = rho -(Y[1]/r);
        R[2] = rho*((Y[0]*Y[0])/r -Y[1]);

    }

}

void RK4Step(double t, double *Y, void (*RHSFunc)(double t, double *Y, double *R),
             double h, int neq){
    
    // definisco i vettori per gli step intermedi
    double Y1[neq], k1[neq], k2[neq], k3[neq], k4[neq];
    
    RHSFunc(t,Y,k1); // calcolo k1 con il RSH con t_n e Y_n

    // scrivo il ciclo per determinare Y_n + k1*h/2
    for( int i = 0 ; i < neq ; i++ ){
        
        Y1[i] = Y[i] + 0.5*h*k1[i];

    }

    RHSFunc(t+0.5*h,Y1,k2); // calcolo k2 con il RSH con t_n+h/2 e Y_n+k1*h/2
    
    // scrivo il ciclo per calcolare Y_{n+1} = Y_n + k2*h/2
    for (int i = 0 ; i < neq ; i++){
        
        Y1[i] = Y[i] + h*k2[i]*0.5;

    }

    RHSFunc(t+0.5*h,Y1,k3); // calcolo k3 con il RSH con t_n+h/2 e Y_n+k2*h/2
    
    // scrivo il ciclo per calcolare Y_{n+1} = Y_n + k3*h
    for (int i = 0 ; i < neq ; i++){
        
        Y1[i] = Y[i] + h*k3[i];

    }

    RHSFunc(t+h,Y1,k4); // calcolo k4 con il RSH con t_n+h e Y_n+k3*h
    
    // scrivo il ciclo per calcolare Y_{n+1} = Y_n + h/6 * ( k1 + 2*k2 + 2*k3 + k4 )
    for (int i = 0 ; i < neq ; i++){
        
        Y[i] += h * ( k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i] ) / 6.0;

    }

}