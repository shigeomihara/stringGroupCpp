/***************************************************************************
 *         StringGroup.hh  2024.1.21--
 ***************************************************************************/
#if !defined(__STRING_GROUP_HH)
#define __STRING_GROUP_HH

#include "stringModel.hh"
// #include <string>
#include "nr3.h"
#include "mins.h"

struct SLPair{
    int s;
    int l;
    int minIndex;
};

struct SLPairForJ{
    int k;  // k=0,1,...,m_gc.K
    int s;  // String number
    int l;  // Substring number
    int paramNum; // 0,1,2,...,5  g,t,VocSTC,IscSTC,VmpSTC,ImpSTC
    double delta;
    double g;
    double t;
    double IscSTC;
    double VocSTC;
    double ImpSTC;
    double VmpSTC;
};

class StringGroup{
private:
    GlobalConstants &m_gc;
    
    StringModel m_smInit;
    std::vector<int> m_vsmNum;
    int m_vsmNumSum {0};

    // smInitのもの
    double m_G;   // W/m^2
    double m_T;   // degC

    double m_Ib0;
    double m_Ib0sg;

    double m_Vmin;
    double m_Vmax;
    
    double m_Imin;
    double m_Imax;
    
    // for bisection search
    double m_Ifunc;

    double ELPSOsearch(double X[GlobalConstants::K], int s, int l);
    double getE(double X[GlobalConstants::K], int s, int l);
    double amCalcGPU();
    bool haveSL(std::vector<SLPair> vsl, int s, int ll);
    void calcJ(double J[GlobalConstants::K][GlobalConstants::S * GlobalConstants::L *6],
	       const double V[GlobalConstants::K],
	       const double Is[GlobalConstants::S][GlobalConstants::K]);
    void calcJ_LM_GPU(const std::vector<SLPairForJ> vsl, 
		      const std::vector<ArgsForCalcLM> vafcLM,
		      const double V[GlobalConstants::K],
		      const double Is[GlobalConstants::S][GlobalConstants::K],
		      std::vector<SLPairForJ> vsl_calc,
		      double J[GlobalConstants::K][GlobalConstants::S*GlobalConstants::L*6]);
    
    double m_aG[GlobalConstants::K], m_aT[GlobalConstants::K];
    double m_aIsg[GlobalConstants::K], m_aVsg[GlobalConstants::K];

    double m_bunbo;
    // double m_lambda {-1.0};
public:
    std::vector<StringModel> m_vsm; // パラメータが変更されたストリング 0,1,2,...
    // Constructor
    StringGroup(GlobalConstants &gcc, double GG, double TT);

    double getI(double V);
    double getV(double I);

    void getI(double Ik[GlobalConstants::K]);
    // double getI_LM(double V);

    double getVmin() const{ return m_Vmin; };
    double getVmax() const{ return m_Vmax; };
    double getImin() const{ return m_Imin; };
    double getImax() const{ return m_Imax; };

    // for bisection search
    double func(double V);

    void addSM(StringModel &sm, int s);
    void setGT(double G, double T, bool doAmCalc=true);
    void refreshMaxMin();

    // for getPmax
    double operator()(const double V);   // returns -P at V=V
    double getPmax(double &Vmp, double &Imp);

    void paramEstim(double G[], double T[], double I[], double V[], std::string Time[]);
    void paramEstim2(double G[], double T[], double I[], double V[], std::string Time[]);

    void distSTCParams();
    void getAMPs(double amps[GlobalConstants::S][GlobalConstants::L][6]);
    void setAMPs(double amps[GlobalConstants::S][GlobalConstants::L][6],
		 bool doSetVarsA0B0=true);
    void saveFileGT5Params(std::string Time[]);
};

#if !defined(UBUNTU)
__global__ void CalcLM_GPU(double *d_Rs, double *d_eta, double *d_Voc, double *d_Isc,
                           double *d_Vmp, double *d_Imp, double *d_Tkel, double *d_NsVt,
                           double *d_W01, double *d_W02, double *d_absA0, double *d_absB0,
                           int numThreads, double alphaSc, double betaOc, double gammaMp,
                           double etad, double *d_E, double *d_Rh, double *d_I0,
                           double *d_Iph, bool *d_good);

__device__ double CalcE_GPU(double Rs, double eta, double Voc, double Isc,
                          double Vmp, double Imp, double Tkel, double NsVt,
                          double W01, double W02, double absA0, double absB0,
                          double alphaSc, double betaOc, double gammaMp,
                          double etad);
__device__ double CalcRh_GPU(double Rs, double eta, double Voc, double Isc,
                             double Vmp, double Imp, double NsVt);
__device__ double CalcI0_GPU(double Rs, double eta, double Rh, double Voc, double Isc,
                             double NsVt);
__device__ double CalcIph_GPU(double Rs, double eta, double Rh, double Voc, double Isc,
                              double NsVt);
#endif
void CalcLM_NoGPU(int idx, double *h_Rs, double *h_eta, double *h_Voc, double *h_Isc,
                  double *h_Vmp, double *h_Imp, double *h_Tkel, double *h_NsVt,
                  double *h_W01, double *h_W02, double *h_absA0, double *h_absB0,
                  int numThreads, double alphaSc, double betaOc, double gammaMp,
                  double etad, double *h_E);
double CalcE_NoGPU(double Rs, double eta, double Voc, double Isc,
                   double Vmp, double Imp, double Tkel, double NsVt,
                   double W01, double W02, double absA0, double absB0,
                   double alphaSc, double betaOc, double gammaMp,
                   double etad);
#endif
