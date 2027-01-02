// -*- C++ -*-
/************************************************************************************
 *                                  stringGroup.cu
 ***********************************************************************************/
#include "globalConstants.hh"
#include "stringGroup.hh"
#include "bisection.hh"
#include <iostream>  /////////////t
#include <iomanip>  /////////////t
#include <random>
#include <string>
#include <functional>  // for bind()
#include <cmath> // for INFINITY
#include <cfloat>  // for DBL_MAX
#include "ludcmp.h" ////////////////////t
#include <sstream>

/** Constructor     *****************************************************************
 * GG (W/m^2), TT (degC)     *******************************************************/
StringGroup::StringGroup(GlobalConstants &gcc, double GG, double TT)
    : m_gc{gcc}, m_G{GG}, m_T{TT}, m_smInit{gcc, GG, TT}{
    // printf("au\n");/////////////////t
    m_Ib0 = m_smInit.getIb0();
    m_Ib0sg = gcc.S*m_Ib0;

    m_Vmin = m_smInit.getVmin();
    m_Vmax = m_smInit.getVmax();
    
    m_Imin = getI(m_Vmax);
    m_Imax = getI(m_Vmin);
}

/*********************** 2026.10.14-- ************************************/
void StringGroup::distSTCParams(){
    // auto gen = std::bind(std::normal_distribution<double>{1.0, 0.01},
    //                      std::default_random_engine{});
    // auto gen = std::bind(std::normal_distribution<double>{1.0, 0.005},
    //                      std::default_random_engine{});
    auto gen = std::bind(std::uniform_real_distribution<double>{1.0-m_gc.randSize, 1.0+m_gc.randSize}, std::default_random_engine{1218});

    printf("StringGroup::distSTCParams(): ");//////////////////////t
    for(int s=0; s < m_gc.S; s++){
	printf(",s=%d ", s);//////////////////t
        StringModel sm(m_gc, m_G, m_T);
        addSM(sm, 1);
        // printf("m_vsm[%d] num=%d m_vsmNumSum=%d\n", s, m_vsmNum[s], m_vsmNumSum);//////////////////////

        for(int ll=0; ll < m_gc.L; ll++){
            // printf("s=%d, l=%d\n", s, ll);///////////////////////t
            Substring ss(m_gc, m_G, m_T);
            AdaptiveModel am(m_gc, m_G, m_T, false); // doCalc=false
            am.changeSTCParams(gen(), gen(), gen(), gen(), gen(), gen(),
                               !(m_gc.haveGPU));
            // am.changeSTCParams(gen(), gen(), gen(), gen(), gen(), gen(),
            // 		       true);
            ss.addAM(am, m_gc.Ns_sub);
            m_vsm[s].addSS(ss, 1);
        }
    }
    printf("\n");////////////////////t

    if(m_gc.haveGPU) amCalcGPU();
    
    refreshMaxMin();
}

/********* return maxEmin (=INFINITY means error) **********************/
double StringGroup::amCalcGPU(){
    double maxEmin {0.0};
    
    std::vector<SLPair> vsl;  // (s,l)'s for which calcLM by GPU will be done
    std::vector<ArgsForCalcLM> vafcLM;
    
    std::vector<SLPair> vsl_calc;  // (s,l)'s for which calcLM by GPU won't be done

    // printf("StringGroup::amCalcGPU()\n");//////////////////
    for(int s=0; s<m_vsm.size(); s++){
	// printf("s=%d, ", s);//////////////////
        for(int l=0; l<m_vsm[s].m_vss.size(); l++){
            // printf("amCalcGPU: s=%d, l=%d\n", s, l);//////////////////
            int minIndex;
            double minDist = m_vsm[s].m_vss[l].m_vam[0].calcSR(minIndex);
            SLPair sl {s, l, minIndex};

	    if(minDist <= m_gc.threshMinDist){
		double Emin {m_gc.sh.m_vsr[minIndex].Emin};
		if(Emin > maxEmin) maxEmin = Emin;
            }else if(minDist > m_gc.threshMinDist && minDist < m_gc.threshDoLM
	       && m_vsm[s].m_vss[l].m_vam[0].calcRh(m_gc.sh.m_vsr[minIndex].Rs,
						    m_gc.sh.m_vsr[minIndex].eta) >= 0.0
	      ){
                vsl.push_back(sl);
		
                ArgsForCalcLM afcLM;
                m_vsm[s].m_vss[l].m_vam[0].getArgsForCalcLM(afcLM);
                afcLM.Rs = m_gc.sh.m_vsr[minIndex].Rs;
                afcLM.eta = m_gc.sh.m_vsr[minIndex].eta;
                vafcLM.push_back(afcLM);
            }else if(minDist > m_gc.threshMinDist){
                vsl_calc.push_back(sl);
            }
        }
    }
    // printf("vsl.size()=%zd, vsl_calc.size()=%zd\n", vsl.size(), vsl_calc.size());///////t

    int numThreads {static_cast<int>(vsl.size())};
    int threadsPerBlock {256};
    int blocksPerGrid {(numThreads + threadsPerBlock -1)/threadsPerBlock};
    // printf("blocksPerGrid=%d, vsl.size()=numThreads=%d\n", blocksPerGrid, numThreads);/////////////t

    size_t size {numThreads*sizeof(double)};
    size_t sizeBool {numThreads*sizeof(bool)};
    double *h_Rs = (double *)malloc(size);
    double *h_eta = (double *)malloc(size);
    double *h_Voc = (double *)malloc(size);
    double *h_Isc = (double *)malloc(size);
    double *h_Vmp = (double *)malloc(size);
    double *h_Imp = (double *)malloc(size);
    double *h_Tkel = (double *)malloc(size);
    double *h_NsVt = (double *)malloc(size);
    double *h_W01 = (double *)malloc(size);
    double *h_W02 = (double *)malloc(size);
    double *h_absA0 = (double *)malloc(size);
    double *h_absB0 = (double *)malloc(size);
    double *h_E = (double *)malloc(size);
    double *h_Rh = (double *)malloc(size);
    double *h_I0 = (double *)malloc(size);
    double *h_Iph = (double *)malloc(size);
    bool *h_good = (bool *)malloc(sizeBool);

    for(int i=0; i<numThreads; i++){
        h_Rs[i] = vafcLM[i].Rs;
        h_eta[i] = vafcLM[i].eta;
        h_Voc[i] = vafcLM[i].Voc;
        h_Isc[i] = vafcLM[i].Isc;
        h_Vmp[i] = vafcLM[i].Vmp;
        h_Imp[i] = vafcLM[i].Imp;
        h_Tkel[i] = vafcLM[i].Tkel;
        h_NsVt[i] = vafcLM[i].NsVt;
        h_W01[i] = vafcLM[i].W01;
        h_W02[i] = vafcLM[i].W02;
        h_absA0[i] = vafcLM[i].absA0;
        h_absB0[i] = vafcLM[i].absB0;
    }

    // for(int idx=0; idx<30; idx++){//////////////////////////t
    //     CalcLM_NoGPU(idx,
    //                  h_Rs, h_eta, h_Voc, h_Isc, h_Vmp, h_Imp, h_Tkel, h_NsVt, h_W01, h_W02,
    //                  h_absA0, h_absB0, numThreads, m_gc.alphaSc, m_gc.betaOc, m_gc.gammaMp,
    //                  m_vsm[0].m_vss[0].m_vam[0].getEtad(), h_E);
    //     printf("idx=%d, Rs=%g, eta=%g, E=%g\n", idx, h_Rs[idx], h_eta[idx], h_E[idx]);
    // }
    // exit(0);//////////////////
    
    double *d_Rs;
    double *d_eta;
    double *d_Voc;
    double *d_Isc;
    double *d_Vmp;
    double *d_Imp;
    double *d_Tkel;
    double *d_NsVt;
    double *d_W01;
    double *d_W02;
    double *d_absA0;
    double *d_absB0;
    double *d_E;
    double *d_Rh;
    double *d_I0;
    double *d_Iph;
    bool *d_good;
    
#if !defined(UBUNTU)
    cudaMalloc(&d_Rs, size);
    cudaMalloc(&d_eta, size);
    cudaMalloc(&d_Voc, size);
    cudaMalloc(&d_Isc, size);
    cudaMalloc(&d_Vmp, size);
    cudaMalloc(&d_Imp, size);
    cudaMalloc(&d_Tkel, size);
    cudaMalloc(&d_NsVt, size);
    cudaMalloc(&d_W01, size);
    cudaMalloc(&d_W02, size);
    cudaMalloc(&d_absA0, size);
    cudaMalloc(&d_absB0, size);
    cudaMalloc(&d_E, size);
    cudaMalloc(&d_Rh, size);
    cudaMalloc(&d_I0, size);
    cudaMalloc(&d_Iph, size);
    cudaMalloc(&d_good, sizeBool);

    cudaMemcpy(d_Rs, h_Rs, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_eta, h_eta, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Voc, h_Voc, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Isc, h_Isc, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Vmp, h_Vmp, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Imp, h_Imp, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Tkel, h_Tkel, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_NsVt, h_NsVt, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_W01, h_W01, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_W02, h_W02, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_absA0, h_absA0, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_absB0, h_absB0, size, cudaMemcpyHostToDevice);

    CalcLM_GPU<<<blocksPerGrid, threadsPerBlock>>>
        (d_Rs, d_eta, d_Voc, d_Isc, d_Vmp, d_Imp, d_Tkel, d_NsVt, d_W01, d_W02,
         d_absA0, d_absB0, numThreads, m_gc.alphaSc, m_gc.betaOc, m_gc.gammaMp,
         m_vsm[0].m_vss[0].m_vam[0].getEtad(), d_E, d_Rh, d_I0, d_Iph, d_good);

    cudaMemcpy(h_Rs, d_Rs, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_eta, d_eta, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_E, d_E, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_Rh, d_Rh, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_I0, d_I0, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_Iph, d_Iph, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_good, d_good, sizeBool, cudaMemcpyDeviceToHost);
    // for(int i=0; i<30; i++){////////////////t
    // // for(int i=0; i<numThreads; i++){////////////////t
    //     printf("E[%d]=%g, Rs=%g, eta=%g, Rh=%g, I0=%g, Iph=%g, good=%d\n", i, h_E[i], h_Rs[i], h_eta[i], h_Rh[i], h_I0[i], h_Iph[i], h_good[i]);
    // }
    
    cudaFree(d_Rs);
    cudaFree(d_eta);
    cudaFree(d_Voc);
    cudaFree(d_Isc);
    cudaFree(d_Vmp);
    cudaFree(d_Imp);
    cudaFree(d_Tkel);
    cudaFree(d_NsVt);
    cudaFree(d_W01);
    cudaFree(d_W02);
    cudaFree(d_absA0);
    cudaFree(d_absB0);
    cudaFree(d_E);
    cudaFree(d_Rh);
    cudaFree(d_I0);
    cudaFree(d_Iph);
    cudaFree(d_good);
#endif

    // if(numThreads > 0) printf("(s,l,good,E)= ");/////////////////t
    for(int i=0; i<numThreads; i++){
        if(h_good[i]==true && h_E[i] < m_gc.EmaxLM){
            // printf("s=%d, l=%d good\n", vsl[i].s, vsl[i].l);//////////////////////////t
            m_vsm[vsl[i].s].m_vss[vsl[i].l].m_vam[0]
                .set5params(h_Rs[i], h_eta[i], h_Rh[i], h_I0[i], h_Iph[i]);
            SearchResult sr {vafcLM[i].Isc, vafcLM[i].Voc, vafcLM[i].Imp, vafcLM[i].Vmp,
                             vafcLM[i].Tkel, vafcLM[i].absA0, vafcLM[i].absB0,
                             h_Rs[i], h_eta[i], h_Rh[i], h_I0[i], h_Iph[i], h_E[i]};
            if(m_gc.sh.haveSearchResult(sr) < 0){
                m_gc.sh.m_vsr.push_back(sr);  // save a search result in the history
            }
	    if(h_E[i] > maxEmin) maxEmin = h_E[i];
        }else{
	    // printf("(%d,%d,%d,%g), ", vsl[i].s, vsl[i].l, h_good[i], h_E[i]);//////////t
            vsl_calc.push_back(vsl[i]);
        }
    }
    // if(numThreads > 0) printf("\n");/////////////////t
    
    free(h_Rs);
    free(h_eta);
    free(h_Voc);
    free(h_Isc);
    free(h_Vmp);
    free(h_Imp);
    free(h_Tkel);
    free(h_NsVt);
    free(h_W01);
    free(h_W02);
    free(h_absA0);
    free(h_absB0);
    free(h_E);
    free(h_Rh);
    free(h_I0);
    free(h_Iph);
    free(h_good);

    if(vsl_calc.size()>0){
	// printf("do AdaptiveModel.calc(), (s,l)= ");///////////////////
	// for(int s=0; s<m_vsm.size(); s++){
	//     for(int ll=0; ll<m_vsm[s].m_vss.size(); ll++){
	// 	if(haveSL(vsl_calc, s, ll)){
	for(int i=0; i<vsl_calc.size(); i++){
	    // printf("(%d,%d), ", vsl_calc[i].s, vsl_calc[i].l);//////////////////
	    double Emin = m_vsm[vsl_calc[i].s].m_vss[vsl_calc[i].l].m_vam[0].calc();
	    if(Emin > maxEmin) maxEmin = Emin;
	}
	// 	}
	//     }
	// }
	// printf("\n");/////////////////////
    }

    return maxEmin;
}

/*************************************************************************/
bool StringGroup::haveSL(std::vector<SLPair> vsl, int s, int ll){
    for(int i=0; i<vsl.size(); i++){
        if(vsl[i].s==s && vsl[i].l==ll) return true;
    }

    return false;
}

#if !defined(UBUNTU)
/************************************************************************/
__global__ void CalcLM_GPU(double *d_Rs, double *d_eta, double *d_Voc, double *d_Isc,
                           double *d_Vmp, double *d_Imp, double *d_Tkel, double *d_NsVt,
                           double *d_W01, double *d_W02, double *d_absA0, double *d_absB0,
                           int numThreads, double alphaSc, double betaOc, double gammaMp,
                           double etad, double *d_E, double *d_Rh, double *d_I0,
                           double *d_Iph, bool *d_good){
    int idx = blockDim.x * blockIdx.x + threadIdx.x;
    if(idx >= numThreads) return;

    double Rs = d_Rs[idx];
    double eta = d_eta[idx];
    double Voc = d_Voc[idx];
    double Isc = d_Isc[idx];
    double Vmp = d_Vmp[idx];
    double Imp = d_Imp[idx];
    double Tkel = d_Tkel[idx];
    double NsVt = d_NsVt[idx];
    double W01 = d_W01[idx];
    double W02 = d_W02[idx];
    double absA0 = d_absA0[idx];
    double absB0 = d_absB0[idx];

    //double deltaRs {Rs>1.0e-4? Rs*1.0e-4: 1.0e-8};
    double deltaRs {max(Rs*1.0e-4, sqrt(DBL_MIN))};
    // double deltaEta {eta>1.0e-2? eta*1.0e-4: 1.0e-6};
    double deltaEta {max(eta*1.0e-4, sqrt(DBL_MIN))};

    double E = CalcE_GPU(Rs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                         absA0, absB0, alphaSc, betaOc, gammaMp, etad);

    double J[2];
    J[0] = (CalcE_GPU(Rs+deltaRs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                      absA0, absB0, alphaSc, betaOc, gammaMp, etad) - E)/deltaRs; 
    J[1] = (CalcE_GPU(Rs, eta+deltaEta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                      absA0, absB0, alphaSc, betaOc, gammaMp, etad) - E)/deltaEta; 

    double lambda {(J[0]*J[0]+J[1]*J[1])*0.5e-3};

    bool first {true};
    double Rh;
    double ETmp;

    double Rs_RhPos {Rs};
    double eta_RhPos {eta};
    bool syuuryou {false};
    
    while(true){
        if(!first){
            // deltaRs = (Rs>1.0e-4? Rs*1.0e-4: 1.0e-8);
            // deltaEta = (eta>1.0e-2? eta*1.0e-4: 1.0e-6);
	    deltaRs = max(Rs*1.0e-4, sqrt(DBL_MIN));
	    deltaEta = max(eta*1.0e-4, sqrt(DBL_MIN));

            E = CalcE_GPU(Rs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                          absA0, absB0, alphaSc, betaOc, gammaMp, etad);

            J[0] = (CalcE_GPU(Rs+deltaRs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                              absA0, absB0, alphaSc, betaOc, gammaMp, etad) - E)/deltaRs; 
            J[1] = (CalcE_GPU(Rs, eta+deltaEta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                              absA0, absB0, alphaSc, betaOc, gammaMp, etad) - E)/deltaEta; 
        }

        double Delta[2];
        while(true){
            double a[4];
            a[0] = J[0]*J[0] + lambda;
            a[1] = J[0]*J[1];
            a[2] = a[1];
            a[3] = J[1]*J[1] + lambda;
            
            double b[2];
            b[0] = -J[0]*E;
            b[1] = -J[1]*E;

            double det {a[0]*a[3]-a[1]*a[2]};
            Delta[0] = (b[0]*a[3]-b[1]*a[1])/det;
            Delta[1] = (b[1]*a[0]-b[0]*a[2])/det;

            double RsTmp {Rs+Delta[0]};
            double etaTmp {eta+Delta[1]};
	    ETmp = CalcE_GPU(RsTmp, etaTmp, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
			     absA0, absB0, alphaSc, betaOc, gammaMp, etad);
            if(RsTmp >= 0.0 && etaTmp > 0.0 && ETmp < E){
                lambda *= 0.1;
                break;
            }else{
                lambda *= 10.0;
                if(lambda >= DBL_MAX/1000.0){
		    syuuryou = true;
		    break;
                }
            }
        }

	if(syuuryou) break;
	
        Rs += Delta[0];
        eta += Delta[1];

	if(CalcRh_GPU(Rs, eta, Voc, Isc, Vmp, Imp, NsVt)>=0.0){
	    Rs_RhPos = Rs;
	    eta_RhPos = eta;
	}
	
        if(Delta[0]*Delta[0]+Delta[1]*Delta[1] < 1.0e-10*(Rs*Rs+eta*eta)){
            break;
        }
        
        first = false;
    }

    Rh = CalcRh_GPU(Rs, eta, Voc, Isc, Vmp, Imp, NsVt);
    if(Rh < 0.0){
	Rs = Rs_RhPos;
	eta = eta_RhPos;
	Rh = CalcRh_GPU(Rs, eta, Voc, Isc, Vmp, Imp, NsVt);
    }
    
    d_Rs[idx] = Rs;
    d_eta[idx] = eta;
    d_Rh[idx] = Rh;
    double I0 = CalcI0_GPU(Rs, eta, Rh, Voc, Isc, NsVt);
    d_I0[idx] = I0;
    double Iph = CalcIph_GPU(Rs, eta, Rh, Voc, Isc, NsVt);
    d_Iph[idx] = Iph;
    
    // if(Rs>=0.0 && eta>=0.0 && Rh>=0.0 && I0>=0.0 && Iph>=0.0) d_good[idx] = true;
    if(isfinite(Rh) && isfinite(I0) && isfinite(Iph)
       && Rh>=0.0 && I0>=0.0 && Iph>=0.0) d_good[idx] = true;
    else d_good[idx] = false;
    
    d_E[idx] = CalcE_GPU(Rs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                         absA0, absB0, alphaSc, betaOc, gammaMp, etad);
}
 
/************************************************************************/
__device__ double CalcE_GPU(double Rs, double eta, double Voc, double Isc,
                            double Vmp, double Imp, double Tkel, double NsVt,
                            double W01, double W02, double absA0, double absB0,
                            double alphaSc, double betaOc, double gammaMp,
                            double etad){
    double TInv = 1.0/Tkel;
    
    double VocMiVmp = Voc-Vmp;
    double IscMiImp = Isc-Imp;
  
    double RsIsc = Rs*Isc;
    double RsImp = Rs*Imp;
    double VmpPluRsImp = Vmp +RsImp;
    double RsImpMiVmp = RsImp-Vmp;
    
    double etaNsVt = eta*NsVt;
    double x =Voc/etaNsVt, y=RsIsc/etaNsVt, z=VmpPluRsImp/etaNsVt;
    
    if(x==y) return INFINITY;

    double Rh;
    double ZpXY = NAN;
    double eyx, ezx, exy, ezy, exz, eyz;

    if(x>=y && x>=z){
        eyx = exp(y-x);
        ezx = exp(z-x);
        Rh = ( ( Vmp +VocMiVmp*eyx -Voc*ezx )
               / ( IscMiImp +Imp*eyx -Isc*ezx ) ) - Rs;
        ZpXY = ezx/(1.0-eyx);
    }else if(y >= z){
        exy = exp(x-y);
        ezy = exp(z-y);
        Rh = ( ( Vmp*exy +VocMiVmp -Voc*ezy )
               / ( IscMiImp*exy +Imp -Isc*ezy ) ) - Rs;
        ZpXY = ezy/(exy-1.0);
    }else{
        exz = exp(x-z);
        eyz = exp(y-z);
        Rh = ( ( Vmp*exz +VocMiVmp*eyz -Voc )
               / ( IscMiImp*exz +Imp*eyz -Isc ) ) - Rs;
    }

    // Rh==NAN, <0.0 is allowed.
    
    double I01 = ( (Rh+Rs)*Isc -Voc )/Rh;
      
    double oneXY, XoneXY, XpXY;
    if(x>=y){
        double eyx1 = exp(y-x);
        double emx = exp(-x);
        oneXY = emx/(1.0-eyx1);
        XoneXY = (1.0-emx)/(1.0-eyx1);
        XpXY = 1.0/(1.0-eyx1);
    }else{
        double exy1 = exp(x-y);
        double emy = exp(-y);
        oneXY = emy/(exy1-1.0);
        XoneXY = (exy1-emy)/(exy1-1.0);
        XpXY = exy1/(exy1-1.0);
    }
      
    double I0 = I01*oneXY;
    if(I0==INFINITY || I0==NAN || I0<0.0) return INFINITY;

    double Iph = I01*XoneXY +Voc/Rh;
      
    if(Iph==INFINITY || Iph==NAN || Iph<0.0) return INFINITY;

    double P0 = RsImpMiVmp/etaNsVt*I01;
    double P1 = (RsImpMiVmp +Rh*Imp )/Rh;

    double absA, lnZpXY, XYpZ;
    if( ZpXY != NAN ){
        absA = abs(P0*ZpXY+P1);
    }else{
        if(x > y) lnZpXY = -log(exz-eyz);
        else lnZpXY = -log(eyz-exz);

        XYpZ = exz-eyz;

        double Atilder = lnZpXY +log( abs(P0 +P1*XYpZ) +abs(XYpZ) );
        absA = exp(Atilder)-1.0;
    }
	    
    if(absA==INFINITY || absA==NAN) return INFINITY;

    double W0 = (W01 +W02/eta)/eta;
    double I0d = W0*I0;
    double etadPerEta = etad/eta;

    double Rsd = (etadPerEta -alphaSc +TInv)*Rs +etaNsVt/Isc*(exp(-y)-1.0)*W0;

    double W1 = Rh*( Voc/etaNsVt*( etadPerEta -betaOc +TInv ) -W0 );
    double W2 = (Rsd +(Rs+Rh)*alphaSc)*Isc +Rh*I0d -betaOc*Voc;  // +Rh*I0d modified 2024.1.21

    double RhdPerRh = ( I01*XpXY*W1 +W2 )/(RsIsc-Voc);

    double Iphd = (Rsd -Rs*RhdPerRh +(Rs+Rh)*alphaSc)*Isc/Rh;

    double xxx = -Imp*Rsd -gammaMp*Vmp;
    double W3 = I01*( ( xxx +VmpPluRsImp*(etadPerEta +TInv) )/etaNsVt -W0 );
    double W4 = ( xxx +VmpPluRsImp*RhdPerRh )/Rh +Iphd +I0d;

    double absB;
    if( ZpXY != NAN ){
        absB = abs(ZpXY*W3 +W4);
    }else{
        double Btilder = lnZpXY +log( abs(W3+W4*XYpZ)+abs(XYpZ) );
        absB = exp(Btilder)-1.0;
    }

    if(absB==INFINITY || absB==NAN) return INFINITY;
    
    return absA/absA0 +absB/absB0;
}

/********************************************************************/
__device__ double CalcRh_GPU(double Rs, double eta, double Voc, double Isc,
                             double Vmp, double Imp, double NsVt){
    double Rh;
    double etaNsVt = eta*NsVt;
    double x =Voc/etaNsVt, y=Rs*Isc/etaNsVt, z=(Vmp+Rs*Imp)/etaNsVt;
    
    if(x>=y && x>=z){
        double eyx = exp(y-x);
        double ezx = exp(z-x);
        Rh = ( ( Vmp +(Voc-Vmp)*eyx -Voc*ezx )
               / ( Isc-Imp +Imp*eyx -Isc*ezx ) ) - Rs;
    }else if(y >= z){
        double exy = exp(x-y);
        double ezy = exp(z-y);
        Rh = ( ( Vmp*exy +Voc-Vmp -Voc*ezy )
               / ( (Isc-Imp)*exy +Imp -Isc*ezy ) ) - Rs;
    }else{
        double exz = exp(x-z);
        double eyz = exp(y-z);
        Rh = ( ( Vmp*exz +(Voc-Vmp)*eyz -Voc )
               / ( (Isc-Imp)*exz +Imp*eyz -Isc ) ) - Rs;
    }

    return Rh;

}

/******************************************************************************/
__device__ double CalcI0_GPU(double Rs, double eta, double Rh, double Voc, double Isc,
                             double NsVt){
    double etaNsVt = eta*NsVt;
    double x =Voc/etaNsVt, y=Rs*Isc/etaNsVt;
  
    double I01 = ((Rh +Rs)*Isc -Voc)/Rh;
      
    double oneXY;
    if(x>=y){
        oneXY = std::exp(-x)/(1.0-std::exp(y-x));
    }else{
        oneXY = std::exp(-y)/(std::exp(x-y)-1.0);
    }
      
    double I0 = I01*oneXY;
    return I0;
}

/******************************************************************************/
__device__ double CalcIph_GPU(double Rs, double eta, double Rh, double Voc, double Isc,
                              double NsVt){
    double etaNsVt = eta*NsVt;
    double x =Voc/etaNsVt, y=Rs*Isc/etaNsVt;
  
    double XoneXY;
    if(x>=y){
        XoneXY = (1.0-std::exp(-x))/(1.0-std::exp(y-x));
    }else{
        double exy = std::exp(x-y);
        XoneXY = (exy-std::exp(-y))/(exy-1.0);
    }
      
    double Iph = ( ((Rh +Rs )*Isc -Voc)*XoneXY +Voc )/Rh;
    return Iph;
}

#endif

/************************************************************************/
void CalcLM_NoGPU(int idx, double *h_Rs, double *h_eta, double *h_Voc, double *h_Isc,
                  double *h_Vmp, double *h_Imp, double *h_Tkel, double *h_NsVt,
                  double *h_W01, double *h_W02, double *h_absA0, double *h_absB0,
                  int numThreads, double alphaSc, double betaOc, double gammaMp,
                  double etad, double *h_E){
    // int idx = blockDim.x * blockIdx.x + threadIdx.x;
    // if(idx >= numThreads) return;

    double Rs = h_Rs[idx];
    double eta = h_eta[idx];
    double Voc = h_Voc[idx];
    double Isc = h_Isc[idx];
    double Vmp = h_Vmp[idx];
    double Imp = h_Imp[idx];
    double Tkel = h_Tkel[idx];
    double NsVt = h_NsVt[idx];
    double W01 = h_W01[idx];
    double W02 = h_W02[idx];
    double absA0 = h_absA0[idx];
    double absB0 = h_absB0[idx];

    // double deltaRs {Rs>1.0e-4? Rs*1.0e-4: 1.0e-8};
    // double deltaEta {eta>1.0e-2? eta*1.0e-4: 1.0e-6};
    double deltaRs = max(Rs*1.0e-4, sqrt(DBL_MIN));
    double deltaEta = max(eta*1.0e-4, sqrt(DBL_MIN));

    double E = CalcE_NoGPU(Rs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                           absA0, absB0, alphaSc, betaOc, gammaMp, etad);

    double J[2];
    J[0] = (CalcE_NoGPU(Rs+deltaRs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                        absA0, absB0, alphaSc, betaOc, gammaMp, etad) - E)/deltaRs; 
    J[1] = (CalcE_NoGPU(Rs, eta+deltaEta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                        absA0, absB0, alphaSc, betaOc, gammaMp, etad) - E)/deltaEta; 

    double lambda {(J[0]*J[0]+J[1]*J[1])*0.5e-3};

    bool first {true};
    
    while(true){
        if(!first){
            // deltaRs = (Rs>1.0e-4? Rs*1.0e-4: 1.0e-8);
            // deltaEta = (eta>1.0e-2? eta*1.0e-4: 1.0e-6);
	    deltaRs = max(Rs*1.0e-4, sqrt(DBL_MIN));
	    deltaEta = max(eta*1.0e-4, sqrt(DBL_MIN));

            E = CalcE_NoGPU(Rs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                            absA0, absB0, alphaSc, betaOc, gammaMp, etad);

            J[0] = (CalcE_NoGPU(Rs+deltaRs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                                absA0, absB0, alphaSc, betaOc, gammaMp, etad) - E)/deltaRs; 
            J[1] = (CalcE_NoGPU(Rs, eta+deltaEta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                                absA0, absB0, alphaSc, betaOc, gammaMp, etad) - E)/deltaEta; 
        }

        double Delta[2];
        while(true){
            double a[4];
            a[0] = J[0]*J[0] + lambda;
            a[1] = J[0]*J[1];
            a[2] = a[1];
            a[3] = J[1]*J[1] + lambda;
            
            double b[2];
            b[0] = -J[0]*E;
            b[1] = -J[1]*E;

            double det {a[0]*a[3]-a[1]*a[2]};
            Delta[0] = (b[0]*a[3]-b[1]*a[1])/det;
            Delta[1] = (b[1]*a[0]-b[0]*a[2])/det;

            double RsTmp {Rs+Delta[0]};
            double etaTmp {eta+Delta[1]};
            if(RsTmp >= 0.0 && etaTmp > 0.0
               && CalcE_NoGPU(RsTmp, etaTmp, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                              absA0, absB0, alphaSc, betaOc, gammaMp, etad) < E
	      ){
                lambda *= 0.1;
                break;
            }else{
                lambda *= 10.0;
                if(lambda >= DBL_MAX/1000.0){
                    h_E[idx] = INFINITY;
                    return;
                }
            }
        }

        Rs += Delta[0];
        eta += Delta[1];
        printf("idx=%d, Rs=%g, eta=%g, DeltaRs=%g, DeltaEta=%g, lambda=%g, E=%g\n",
               idx, Rs, eta, Delta[0], Delta[1], lambda,
               CalcE_NoGPU(Rs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                           absA0, absB0, alphaSc, betaOc, gammaMp, etad));/////////////t

        // if(Delta[0]*Delta[0]+Delta[1]*Delta[1] < 1.0e-5*(Rs*Rs+eta*eta)){
        if(Delta[0]*Delta[0]+Delta[1]*Delta[1] < 1.0e-10*(Rs*Rs+eta*eta)){
            break;
        }
        
        first = false;
    }

    h_Rs[idx] = Rs;
    h_eta[idx] = eta;
    h_E[idx] = CalcE_NoGPU(Rs, eta, Voc, Isc, Vmp, Imp, Tkel, NsVt, W01, W02,
                           absA0, absB0, alphaSc, betaOc, gammaMp, etad);
}

/************************************************************************/
double CalcE_NoGPU(double Rs, double eta, double Voc, double Isc,
                   double Vmp, double Imp, double Tkel, double NsVt,
                   double W01, double W02, double absA0, double absB0,
                   double alphaSc, double betaOc, double gammaMp,
                   double etad){
    double TInv = 1.0/Tkel;
    
    double VocMiVmp = Voc-Vmp;
    double IscMiImp = Isc-Imp;
  
    double RsIsc = Rs*Isc;
    double RsImp = Rs*Imp;
    double VmpPluRsImp = Vmp +RsImp;
    double RsImpMiVmp = RsImp-Vmp;
    
    double etaNsVt = eta*NsVt;
    double x =Voc/etaNsVt, y=RsIsc/etaNsVt, z=VmpPluRsImp/etaNsVt;
    
    if(x==y) return INFINITY;

    double Rh;
    double ZpXY = NAN;
    double eyx, ezx, exy, ezy, exz, eyz;

    if(x>=y && x>=z){
        eyx = std::exp(y-x);
        ezx = std::exp(z-x);
        Rh = ( ( Vmp +VocMiVmp*eyx -Voc*ezx )
               / ( IscMiImp +Imp*eyx -Isc*ezx ) ) - Rs;
        ZpXY = ezx/(1.0-eyx);
    }else if(y >= z){
        exy = std::exp(x-y);
        ezy = std::exp(z-y);
        Rh = ( ( Vmp*exy +VocMiVmp -Voc*ezy )
               / ( IscMiImp*exy +Imp -Isc*ezy ) ) - Rs;
        ZpXY = ezy/(exy-1.0);
    }else{
        exz = std::exp(x-z);
        eyz = std::exp(y-z);
        Rh = ( ( Vmp*exz +VocMiVmp*eyz -Voc )
               / ( IscMiImp*exz +Imp*eyz -Isc ) ) - Rs;
    }

    // Rh==NAN, <0.0 is allowed.
    
    double I01 = ( (Rh+Rs)*Isc -Voc )/Rh;
      
    double oneXY, XoneXY, XpXY;
    if(x>=y){
        double eyx1 = std::exp(y-x);
        double emx = std::exp(-x);
        oneXY = emx/(1.0-eyx1);
        XoneXY = (1.0-emx)/(1.0-eyx1);
        XpXY = 1.0/(1.0-eyx1);
    }else{
        double exy1 = std::exp(x-y);
        double emy = std::exp(-y);
        oneXY = emy/(exy1-1.0);
        XoneXY = (exy1-emy)/(exy1-1.0);
        XpXY = exy1/(exy1-1.0);
    }
      
    double I0 = I01*oneXY;
    if(I0==INFINITY || I0==NAN || I0<0.0) return INFINITY;

    double Iph = I01*XoneXY +Voc/Rh;
      
    if(Iph==INFINITY || Iph==NAN || Iph<0.0) return INFINITY;

    double P0 = RsImpMiVmp/etaNsVt*I01;
    double P1 = (RsImpMiVmp +Rh*Imp )/Rh;

    double absA, lnZpXY, XYpZ;
    if( ZpXY != NAN ){
        absA = std::abs(P0*ZpXY+P1);
    }else{
        if(x > y) lnZpXY = -log(exz-eyz);
        else lnZpXY = -log(eyz-exz);

        XYpZ = exz-eyz;

        double Atilder = lnZpXY +log( abs(P0 +P1*XYpZ) +abs(XYpZ) );
        absA = exp(Atilder)-1.0;
    }
	    
    if(absA==INFINITY || absA==NAN) return INFINITY;

    double W0 = (W01 +W02/eta)/eta;
    double I0d = W0*I0;
    double etadPerEta = etad/eta;

    double Rsd = (etadPerEta -alphaSc +TInv)*Rs +etaNsVt/Isc*(std::exp(-y)-1.0)*W0;

    double W1 = Rh*( Voc/etaNsVt*( etadPerEta -betaOc +TInv ) -W0 );
    double W2 = (Rsd +(Rs+Rh)*alphaSc)*Isc +Rh*I0d -betaOc*Voc;  // +Rh*I0d modified 2024.1.21

    double RhdPerRh = ( I01*XpXY*W1 +W2 )/(RsIsc-Voc);

    double Iphd = (Rsd -Rs*RhdPerRh +(Rs+Rh)*alphaSc)*Isc/Rh;

    double xxx = -Imp*Rsd -gammaMp*Vmp;
    double W3 = I01*( ( xxx +VmpPluRsImp*(etadPerEta +TInv) )/etaNsVt -W0 );
    double W4 = ( xxx +VmpPluRsImp*RhdPerRh )/Rh +Iphd +I0d;

    double absB;
    if( ZpXY != NAN ){
        absB = abs(ZpXY*W3 +W4);
    }else{
        double Btilder = lnZpXY +log( abs(W3+W4*XYpZ)+abs(XYpZ) );
        absB = exp(Btilder)-1.0;
    }

    if(absB==INFINITY || absB==NAN) return INFINITY;
    
    return absA/absA0 +absB/absB0;
}

/** Calculate stringGroup current I (A) for voltage V (V)    ************************
 *  入力： m_Vmin, m_Vmax, m_Ib0sg, m_vsm
 *  関数呼び出し： m_smInit,getI, m_vsm[i].getI      *******************************/
double StringGroup::getI(double V){
    if(V < m_Vmin) return std::numeric_limits<double>::infinity();
    else if(m_Vmax < V) return -m_Ib0sg;
    else{
        double I;
        if(m_vsmNumSum < m_gc.S){
            I = (m_gc.S-m_vsmNumSum) * m_smInit.getI(V);
            // printf("V=%g, m_smInit.getI(V)=%g\n", V, m_smInit.getI(V));//////
        }else I = 0.0;
	
        for(int i=0; i<m_vsm.size(); i++){
            I += m_vsm[i].getI(V)*m_vsmNum[i];
            //printf("i=%d, V=%g, m_vsm[i].getI(V)=%g\n", i, V, m_vsm[i].getI(V));/////
        }
        return I;
    }
}

// /*********************** 2026.11.5-- ******************************/
// double StringGroup::getI_LM(double V){
//     // printf("getI_LM V=%g\n", V);//////////////////////t
//     for(int s=0; s<m_vsm.size(); s++){
//         for(int l=0; l<m_vsm[s].m_vss.size(); l++){
//             printf("substring (%d, %d)\n", s, l);///////////////////////t
//             printf("g=%g, t=%g, rVocSTC=%g, rIscSTC=%g, rVmpSTC=%g, rImpSTC=%g\n",
//                    m_vsm[s].m_vss[l].m_vam[0].get_g(),
//                    m_vsm[s].m_vss[l].m_vam[0].get_t(),
//                    m_vsm[s].m_vss[l].m_vam[0].getVocSTC()*m_gc.Ns/m_gc.VocSTC,
//                    m_vsm[s].m_vss[l].m_vam[0].getIscSTC()/m_gc.IscSTC,
//                    m_vsm[s].m_vss[l].m_vam[0].getVmpSTC()*m_gc.Ns/m_gc.VmpSTC,
//                    m_vsm[s].m_vss[l].m_vam[0].getImpSTC()/m_gc.ImpSTC);///////////t
//         }
//     }
//     exit(0);//////////////////////////t
//     return 0.0;
// }

/** m_aVsg[K]に対するIkを計算して、Ik[K]に書き込む    *******************************/
void StringGroup::getI(double Ik[GlobalConstants::K]){
    for(int k=0; k<m_gc.K; k++){
        Ik[k] = 0.0;
        for(int s=0; s<m_vsm.size(); s++) Ik[k] += m_vsm[s].get_aIk(k);
        Ik[k] += m_smInit.get_aIk(k)*(m_gc.S - m_vsm.size());
    }
}

/** Calculate stringGroup voltage V (V) for current I (A)    ************************
 *  入力： m_Imax, m_Vmin        ***************************************************/
double StringGroup::getV(double I){
    // printf("StringGroup::getV(), m_Vmin=%g, m_Vmax=%g, getI(m_Vmin)=%g, getI(m_Vmax)=%g\n", m_Vmin, m_Vmax, getI(m_Vmin), getI(m_Vmax));///////////////////////
    if(m_Imax < I) return m_Vmin;
    else if(-m_Ib0sg <= I && I < m_Imin) return std::numeric_limits<double>::infinity();
    else if(I < -m_Ib0sg) return  std::numeric_limits<double>::quiet_NaN();
    else{
        Bisection<StringGroup> bis {this};
        m_Ifunc = I;
        return bis.search(m_Vmin, m_Vmax);
    }
    return 0.0;
}

/***************     getIで使われる２分法用のメソッド      **********************/
double StringGroup::func(double V){
    return getI(V)-m_Ifunc;
}

/************************************************************************/
void StringGroup::addSM(StringModel &sm, int s){
    m_vsm.push_back(sm);
    m_vsmNum.push_back(s);
    m_vsmNumSum += s;

    // // printf("Vmin=%g, Vmax=%g, Imin=%g, Imax=%g\n",
    // // 	   m_Vmin, m_Vmax, m_Imin, m_Imax);////////////////
    // double Vmax {sm.getVmax()};
    // if(Vmax > m_Vmax){
    //     m_Vmax = Vmax;
    //     m_Imin = getI(m_Vmax);
    // }
    // double Vmin {sm.getVmin()};
    // if(Vmin > m_Vmin){  // Vmin = max Vmin_i !!
    //     m_Vmin = Vmin;
    //     m_Imax = getI(m_Vmin);
    // }
    // // printf("Vmin=%g, Vmax=%g, Imin=%g, Imax=%g\n",
    // // 	   m_Vmin, m_Vmax, m_Imin, m_Imax);////////////////
}

/******************************************************************/
void StringGroup::setGT(double G, double T, bool doAmCalc){
    m_G = G;
    m_T = T;

    if(m_vsmNumSum < m_gc.S){
        m_smInit.setGT(G, T, doAmCalc);
        m_Ib0 = m_smInit.getIb0();
    }else{
        m_Ib0 = m_vsm[0].getIb0();
    }

    for(int i=0; i<m_vsm.size(); i++){
        // printf("String %d\n", i);///////////////////////////////t
        m_vsm[i].setGT(G, T, doAmCalc);
    }
    
    m_Ib0sg = m_gc.S*m_Ib0;

    // m_Vmin = m_smInit.getVmin();
    // m_Vmax = m_smInit.getVmax();
    // for(int i=0; i<m_vsm.size(); i++){
    //     double Vmax {m_vsm[i].getVmax()};
    //     if(Vmax > m_Vmax) m_Vmax = Vmax;
    //     double Vmin {m_vsm[i].getVmin()};
    //     if(Vmin > m_Vmin) m_Vmin = Vmin;  // Vmin = max Vmin_i !!
    // }	
    
    // m_Imin = getI(m_Vmax);
    // m_Imax = getI(m_Vmin);

}

/****** Refresh maxmin parameters after set5params of adaptiveModel ***********/
void StringGroup::refreshMaxMin(){
    if(m_vsmNumSum < m_gc.S){
        m_smInit.refreshMaxMin();
        m_Vmin = m_smInit.getVmin();
        m_Vmax = m_smInit.getVmax();
    }else{
        m_Vmin = -100.0;   // Vmin = max Vmin_i !!
        // m_Vmin = -100.0;
    }
    
    for(int i=0; i<m_vsm.size(); i++) m_vsm[i].refreshMaxMin();

    for(int i=0; i<m_vsm.size(); i++){
        double Vmax {m_vsm[i].getVmax()};
        if(Vmax > m_Vmax) m_Vmax = Vmax;
        double Vmin {m_vsm[i].getVmin()};
        if(Vmin > m_Vmin) m_Vmin = Vmin;  // Vmin = max Vmin_i !!
    }	
    
    m_Imin = getI(m_Vmax);
    m_Imax = getI(m_Vmin);
}

/********* Return -P for searching maximum P ***************************/
double StringGroup::operator()(const double V){
    return -getI(V)*V;
}
/***************************************************************/
double StringGroup::getPmax(double &Vmp, double &Imp){
    double Voc {getV(0.0)};
    // printf("Voc=%g, m_Ib0sg=%g\n", Voc, m_Ib0sg);//////////////////////////////

    // Golden golden;
    // golden.ax = 0.0;
    // golden.cx = Voc;
    // golden.bx = 0.38197*Voc;  // Golden section
    // Vmp = golden.minimize(*this);
    // double Pmax = -golden.fmin;

    // Brent's method
    Brent brent;
    brent.ax = 0.0;
    brent.cx = Voc;
    brent.bx = 0.38197*Voc;  // Golden section
    Vmp = brent.minimize(*this);
    double Pmax = -brent.fmin;

    Imp = getI(Vmp);
    return Pmax;
}

/**************************************************************************/
void StringGroup::saveFileGT5Params(std::string Time[]){
    stringstream ssFileName {};
    ssFileName << "Dat/gt5params_K" << m_gc.K << "S" << m_gc.S << "L" << m_gc.L
	     << ".dat";
    std::fstream fs {ssFileName.str(), std::ios_base::app};
    fs << std::scientific << std::setprecision(10);

    fs << Time[0] << ", " << Time[m_gc.K-1] << ", ";

    for(int s=0; s < m_gc.S; s++){
	for(int l=0; l < m_gc.L; l++){
	    AdaptiveModel &am {m_vsm[s].m_vss[l].m_vam[0]};
	    fs << "(s" << s << " l" << l << "), g,";
	    fs << am.get_g() << ", t," << am.get_t() << ", Rs," << am.getRs() << ", eta," <<
		am.getEta() << ", Rh," << am.getRh() << ", I0," << am.getI0() << ", Iph," <<
		am.getIph() << ", ";
	}
    }
    fs << std::endl;
    fs.close();
}

/********************** 2026.10.28-- ****************************/
void StringGroup::paramEstim2(double G[], double T[], double Imeas[], double V[], std::string Time[]){
    printf("StringGroup::paramEstim2()\n");/////////////////////t

    double I[GlobalConstants::K];
    double Is[GlobalConstants::S][GlobalConstants::K];
    
    for(int k=0; k < m_gc.K; k++){
	setGT(G[k], T[k], !(m_gc.haveGPU));
	if(m_gc.haveGPU) amCalcGPU();
        refreshMaxMin();
	
        I[k] = 0.0;
	for(int s=0; s<m_vsm.size(); s++){
	    // printf("s=%d, ", s);//////////////////t
	    Is[s][k] = m_vsm[s].getI(V[k]);
	    I[k] += Is[s][k];
	}
	
        printf("%s, k=%d, G=%g, T=%g, Imeas=%g, V=%g --> I=%g\n",
	       Time[k].c_str(), k, G[k], T[k], Imeas[k], V[k], I[k]);////////////t
    }

    double J[GlobalConstants::K][GlobalConstants::S*GlobalConstants::L*6];
    calcJ(J, V, Is);
    
    double JTJ[GlobalConstants::S*GlobalConstants::L*6][GlobalConstants::S*GlobalConstants::L*6];
    double a[GlobalConstants::S*GlobalConstants::L*6][GlobalConstants::S*GlobalConstants::L*6];
    int SL6 {m_gc.S*m_gc.L*6};
    for(int i=0; i<SL6; i++){
	for(int j=0; j<SL6; j++){
	    JTJ[i][j] = 0.0;
	    for(int k=0; k<m_gc.K; k++){
		JTJ[i][j] += J[k][i]*J[k][j];
	    }
	}
    }

    double lambda {0.0};
    for(int i=0; i<SL6; i++) lambda += JTJ[i][i];
    lambda *= 1.0e-3/(SL6*m_gc.K);
    printf("Initial lambda=%g\n", lambda);///////////////////t
    
    double ampsOrig[GlobalConstants::S][GlobalConstants::L][6];
    getAMPs(ampsOrig);

    bool breakFlag {false};
    while(true){ // Outside loop
	for(int i=0; i<SL6; i++){
	    for(int j=0; j<SL6; j++){
		a[i][j] = JTJ[i][j];
	    }
	}
	
	double epsilon[m_gc.K];
	for(int k=0; k < m_gc.K; k++) epsilon[k] = Imeas[k]-I[k];

	double b[GlobalConstants::S*GlobalConstants::L*6];
	for(int i=0; i<SL6; i++){
	    b[i] = 0.0;
	    for(int k=0; k<m_gc.K; k++){
		b[i] += J[k][i]*epsilon[k];
	    }
	}

	double Delta[GlobalConstants::S*GlobalConstants::L*6];
	double amps[GlobalConstants::S][GlobalConstants::L][6];
	
	while(true){ // Inside loop
	    
	    for(int i=0; i<SL6; i++) a[i][i] = JTJ[i][i]+lambda;

	    double aa[(GlobalConstants::S*GlobalConstants::L*6)*(GlobalConstants::S*GlobalConstants::L*6)];
	    int ii {0};
	    for(int i=0; i<SL6; i++){
		for(int j=0; j<SL6; j++){
		    aa[ii] = a[i][j];
		    ii++;
		}
	    }

	    printf("ludcmp: ");////////////////////t
	    LUdcmp ludcmp(aa, GlobalConstants::S*GlobalConstants::L*6);
	    ludcmp.solve(b, Delta, GlobalConstants::S*GlobalConstants::L*6);
	    printf("done.\n");/////////////////
	    
	    ii = 0;
	    for(int s=0; s<m_gc.S; s++){
		for(int l=0; l<m_gc.L; l++){
		    for(int i=0; i<6; i++){
			amps[s][l][i] = ampsOrig[s][l][i]+Delta[ii];
			ii++;
		    }
		}
	    }

	    setAMPs(amps, false);

	    bool finiteMaxEmin {true};
	    printf("(Imeas[k], I[k]): ");///////////////t
	    for(int k=0; k < m_gc.K; k++){
		setGT(G[k], T[k], !(m_gc.haveGPU));  // todo maxEmin for noGPU
		if(m_gc.haveGPU){
		    double maxEmin = amCalcGPU();
		    if(!std::isfinite(maxEmin)){
			finiteMaxEmin = false;
			printf("maxEmin == INFINITY");////////////t
			break;
		    }
		}
		refreshMaxMin();
		I[k] = getI(V[k]);
		printf("k=%d (%g, %g), ", k, Imeas[k], I[k]);//////////////////t
	    }
	    printf("\n");////////////////////////t

	    double Ecur {0.0};
	    double Enew {0.0};
	    if(finiteMaxEmin){
		for(int k=0; k<m_gc.K; k++){
		    Ecur += epsilon[k]*epsilon[k];
		    Enew += (I[k]-Imeas[k])*(I[k]-Imeas[k]);
		}
		printf("##### %s: lambda=%g, Ecur=%g -----> Enew=%g #####\n", Time[0].c_str(), lambda, Ecur, Enew);///////////////t
	    }
	    
	    if(finiteMaxEmin && Enew < Ecur){
		lambda *= 0.1;
		break;
	    }else{
		lambda *= 10.0;
                //if(lambda >= std::numeric_limits<double>::max()/1000.0){
                if(lambda >= 1.0e50){
		    // printf("Too large lambda in StringGroup::paramEstim2()\n");
		    printf("Cannot find Delta[] to decrease E\n");
		    setAMPs(ampsOrig, true);
		    breakFlag = true;
                }
	    }
	    
	    if(breakFlag) break;
	} // while(true) inside

	if(breakFlag) break;

	double sqrAmpsOrig {0.0};
	double sqrDelta {0.0};
	int ii {0};
	for(int s=0; s<m_gc.S; s++){
	    for(int l=0; l<m_gc.L; l++){
		for(int i=0; i<6; i++){
		    sqrAmpsOrig += ampsOrig[s][l][i]*ampsOrig[s][l][i];
		    sqrDelta += Delta[ii]*Delta[ii];
		    ii++;
		}
	    }
	}
	printf("sqrAmpsOrig=%g, sqrDelta=%g\n", sqrAmpsOrig, sqrDelta);////////////////t

	if(sqrDelta < 1.0e-10*sqrAmpsOrig) break;
	
	for(int s=0; s<m_gc.S; s++){
	    for(int l=0; l<m_gc.L; l++){
		for(int i=0; i<6; i++){
		    ampsOrig[s][l][i] = amps[s][l][i];
		}
	    }
	}

	for(int k=0; k < m_gc.K; k++){
	    setGT(G[k], T[k], !(m_gc.haveGPU));
	    if(m_gc.haveGPU) amCalcGPU();
	    refreshMaxMin();
	    I[k] = getI(V[k]);

	    for(int s=0; s<m_vsm.size(); s++){
		Is[s][k] = m_vsm[s].getI(V[k]);
	    }
	}
	
	calcJ(J, V, Is);
	
	for(int i=0; i<SL6; i++){
	    for(int j=0; j<SL6; j++){
		JTJ[i][j] = 0.0;
		for(int k=0; k<m_gc.K; k++){
		    JTJ[i][j] += J[k][i]*J[k][j];
		}
	    }
	}
    } // while(true) outside

    saveFileGT5Params(Time);
}

/*******************************************************************************/
void StringGroup::getAMPs(double amps[GlobalConstants::S][GlobalConstants::L][6]){
    for(int s=0; s<m_gc.S; s++){
	for(int l=0; l<m_gc.L; l++){
	    m_vsm[s].m_vss[l].m_vam[0].getAMParams(amps[s][l]);
	}
    }
}

/*******************************************************************************/
void StringGroup::setAMPs(double amps[GlobalConstants::S][GlobalConstants::L][6],
			 bool doSetVarsA0B0){
    for(int s=0; s<m_gc.S; s++){
	for(int l=0; l<m_gc.L; l++){
	    m_vsm[s].m_vss[l].m_vam[0].setAMParams(amps[s][l], doSetVarsA0B0);
	}
    }
}

/***************************************************************************/
void StringGroup::calcJ(double J[GlobalConstants::K][GlobalConstants::S * GlobalConstants::L *6], const double V[GlobalConstants::K], const double Is[GlobalConstants::S][GlobalConstants::K]){
    std::vector<SLPairForJ> vsl;  // (s,l)'s for which calcLM by GPU will be done
    std::vector<ArgsForCalcLM> vafcLM;
    std::vector<SLPairForJ> vsl_calc;  // (s,l)'s for which calcLM by GPU won't be done

    printf("do StringGroup::calcJ()\n");//////////////t
    bool breakFlag {false};/////////////////t
    for(int k=0; k < m_gc.K; k++){
	// printf("k=%d: ", k);/////////////t
	for(int s=0; s<m_vsm.size(); s++){
	    // printf("s=%d, ", s);//////////////////t
	    
	    for(int l=0; l<m_vsm[s].m_vss.size(); l++){
		// printf("StringGroup::calcJ, s=%d, l=%d\n", s, l);//////////////////t
		
		AdaptiveModel &am {m_vsm[s].m_vss[l].m_vam[0]};
		
		double ampOrig[6];
		am.getAMParams(ampOrig);  // Order: g,t,Isc,Voc,Imp,Vmp
			
		for(int i=0; i<6; i++){
		    double amp[6];
		    for(int j=0; j<6; j++) amp[j] = ampOrig[j];
		
		    double delta;
		    if(amp[i]==0.0) delta = 1.0e-4;  // Initially m_t == 0.0 
		    else delta = std::max(std::abs(amp[i])*1.0e-4,
					  std::sqrt(std::numeric_limits<double>::min()));
		    
		    amp[i] += delta;
		    
		    am.setAMParams(amp);   // do also setVars(), calcA0B0, g,t,IscSTC,VocSTC,..., Isc, Voc, Imp,...,A0,B0が変わった
		    
		    SLPairForJ sl {k, s, l, i, delta, amp[0], amp[1], amp[2], amp[3]
				   ,amp[4], amp[5]};

		    ArgsForCalcLM afcLM;
		    am.getArgsForCalcLM(afcLM);  // Isc,Voc,...を取り出した

		    SearchResult sr {afcLM.Isc, afcLM.Voc, afcLM.Imp, afcLM.Vmp,
				     afcLM.Tkel, afcLM.absA0, afcLM.absB0};
		    double minDist;
		    int minIndex = m_gc.sh.nearestSearchResult(sr, minDist);
		    SearchResult nsr {m_gc.sh.m_vsr[minIndex]};

		    if(minDist < m_gc.threshMinDist){
			am.set5params(nsr.Rs, nsr.eta, nsr.Rh, nsr.I0, nsr.Iph);
			m_vsm[s].refreshMaxMin();
			double Isk {m_vsm[s].getI(V[k])};
			J[k][(m_gc.L*s+l)*6+i] = ( Isk - Is[s][k] )/delta;

		    }else if(minDist < m_gc.threshDoLM
			     && am.calcRh(nsr.Rs, nsr.eta) >= 0.0){
			vsl.push_back(sl);

			afcLM.Rs = nsr.Rs;
			afcLM.eta = nsr.eta;
			vafcLM.push_back(afcLM);
		    }else{
			// printf("k=%d, s=%d, l=%d, i=%d, minDist=%g\n",
			//        k, s, l, i, minDist);/////////////////////t
			// printf("af: Isc=%g, Voc=%g, Imp=%g, Vmp=%g, Tkel=%g\n",
			//        afcLM.Isc, afcLM.Voc, afcLM.Imp, afcLM.Vmp, afcLM.Tkel); 
			// printf("sr: Isc=%g, Voc=%g, Imp=%g, Vmp=%g, Tkel=%g\n",
			//        nsr.Isc, nsr.Voc, nsr.Imp, nsr.Vmp, nsr.Tkel);
			vsl_calc.push_back(sl);

			if(breakFlag) break;
		    }
		    if(breakFlag) break;
		} // i

		am.setAMParams(ampOrig);
		
		if(breakFlag) break;
	    } // l
	    if(breakFlag) break;
	} // s
	// printf("\n");///////////////////t
	if(breakFlag) break;
    } // k
    
    // printf("vsl.size()=%zu, vsl_calc.size()=%zu\n", vsl.size(), vsl_calc.size());///////t
    // if(vsl_calc.size()>0)
    // 	printf("vsl_calc[0] k=%d, s=%d, l=%d, i=%d\n", vsl_calc[0].k, vsl_calc[0].s, vsl_calc[0].l, vsl_calc[0].paramNum);////////////////t

    // do LM algorithm by GPU
    if(vsl.size() > 0){
	calcJ_LM_GPU(vsl, vafcLM, V, Is, vsl_calc, J);
    }
    
    if(vsl_calc.size()>0){
	// printf("do %zu AdaptiveModel.calc(), i= ", vsl_calc.size());///////////////////t
	for(int i=0; i<vsl_calc.size(); i++){
	    // if(i%100==0) printf("%d, ", i);///////////////////////t
	    // printf("(%d,%d,%d,%d), ", vsl_calc[i].k,  vsl_calc[i].s,  vsl_calc[i].l,  vsl_calc[i].paramNum);///////////////////t 
	    AdaptiveModel &am {m_vsm[vsl_calc[i].s].m_vss[vsl_calc[i].l].m_vam[0]};

	    double ampOrig[6];
	    am.getAMParams(ampOrig);

	    am.setAMParams(vsl_calc[i].g, vsl_calc[i].t, vsl_calc[i].IscSTC,
			   vsl_calc[i].VocSTC, vsl_calc[i].ImpSTC, vsl_calc[i].VmpSTC);  // do also setVars(), calcA0B0()
	    am.calc();
	    
	    m_vsm[vsl_calc[i].s].refreshMaxMin();
	    double Isk {m_vsm[vsl_calc[i].s].getI(V[vsl_calc[i].k])};
	    J[vsl_calc[i].k][(m_gc.L*vsl_calc[i].s+vsl_calc[i].l)*6+vsl_calc[i].paramNum]
		= (Isk - Is[vsl_calc[i].s][vsl_calc[i].k])/vsl_calc[i].delta;

	    am.setAMParams(ampOrig);
	}
	// printf("\n");///////////////////////////t
    }

    // printf("J: ");//////////////////////////t
    // for(int k=0; k<m_gc.K; k++){
    // 	printf("k=%d", k);/////////////t
    // 	for(int j=0; j<m_gc.S*m_gc.L*6; j++){
    // 	    if(j%10==0) printf("\n");
    // 	    printf("%d:%g ", j%6, J[k][j]);
    // 	}
    // 	printf("\n");
    // }
    // printf("\n");
}

/*********************************************************************************/
void StringGroup::calcJ_LM_GPU(const std::vector<SLPairForJ> vsl,
			       const std::vector<ArgsForCalcLM> vafcLM,
			       const double V[GlobalConstants::K],
			       const double Is[GlobalConstants::S][GlobalConstants::K],
			       std::vector<SLPairForJ> vsl_calc,
			       double J[GlobalConstants::K][GlobalConstants::S*GlobalConstants::L*6]){
    int numThreads {static_cast<int>(vsl.size())};
    int threadsPerBlock {256};
    int blocksPerGrid {(numThreads + threadsPerBlock -1)/threadsPerBlock};
    printf("blocksPerGrid=%d, numThreads=%d\n", blocksPerGrid, numThreads);/////////////t

    size_t size {numThreads*sizeof(double)};
    size_t sizeBool {numThreads*sizeof(bool)};
    double *h_Rs = (double *)malloc(size);
    double *h_eta = (double *)malloc(size);
    double *h_Voc = (double *)malloc(size);
    double *h_Isc = (double *)malloc(size);
    double *h_Vmp = (double *)malloc(size);
    double *h_Imp = (double *)malloc(size);
    double *h_Tkel = (double *)malloc(size);
    double *h_NsVt = (double *)malloc(size);
    double *h_W01 = (double *)malloc(size);
    double *h_W02 = (double *)malloc(size);
    double *h_absA0 = (double *)malloc(size);
    double *h_absB0 = (double *)malloc(size);
    double *h_E = (double *)malloc(size);
    double *h_Rh = (double *)malloc(size);
    double *h_I0 = (double *)malloc(size);
    double *h_Iph = (double *)malloc(size);
    bool *h_good = (bool *)malloc(sizeBool);

    for(int i=0; i<numThreads; i++){
        h_Rs[i] = vafcLM[i].Rs;
        h_eta[i] = vafcLM[i].eta;
        h_Voc[i] = vafcLM[i].Voc;
        h_Isc[i] = vafcLM[i].Isc;
        h_Vmp[i] = vafcLM[i].Vmp;
        h_Imp[i] = vafcLM[i].Imp;
        h_Tkel[i] = vafcLM[i].Tkel;
        h_NsVt[i] = vafcLM[i].NsVt;
        h_W01[i] = vafcLM[i].W01;
        h_W02[i] = vafcLM[i].W02;
        h_absA0[i] = vafcLM[i].absA0;
        h_absB0[i] = vafcLM[i].absB0;
    }

    double *d_Rs;
    double *d_eta;
    double *d_Voc;
    double *d_Isc;
    double *d_Vmp;
    double *d_Imp;
    double *d_Tkel;
    double *d_NsVt;
    double *d_W01;
    double *d_W02;
    double *d_absA0;
    double *d_absB0;
    double *d_E;
    double *d_Rh;
    double *d_I0;
    double *d_Iph;
    bool *d_good;
    
#if !defined(UBUNTU)
    cudaMalloc(&d_Rs, size);
    cudaMalloc(&d_eta, size);
    cudaMalloc(&d_Voc, size);
    cudaMalloc(&d_Isc, size);
    cudaMalloc(&d_Vmp, size);
    cudaMalloc(&d_Imp, size);
    cudaMalloc(&d_Tkel, size);
    cudaMalloc(&d_NsVt, size);
    cudaMalloc(&d_W01, size);
    cudaMalloc(&d_W02, size);
    cudaMalloc(&d_absA0, size);
    cudaMalloc(&d_absB0, size);
    cudaMalloc(&d_E, size);
    cudaMalloc(&d_Rh, size);
    cudaMalloc(&d_I0, size);
    cudaMalloc(&d_Iph, size);
    cudaMalloc(&d_good, sizeBool);

    cudaMemcpy(d_Rs, h_Rs, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_eta, h_eta, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Voc, h_Voc, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Isc, h_Isc, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Vmp, h_Vmp, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Imp, h_Imp, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_Tkel, h_Tkel, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_NsVt, h_NsVt, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_W01, h_W01, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_W02, h_W02, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_absA0, h_absA0, size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_absB0, h_absB0, size, cudaMemcpyHostToDevice);

    CalcLM_GPU<<<blocksPerGrid, threadsPerBlock>>>
        (d_Rs, d_eta, d_Voc, d_Isc, d_Vmp, d_Imp, d_Tkel, d_NsVt, d_W01, d_W02,
         d_absA0, d_absB0, numThreads, m_gc.alphaSc, m_gc.betaOc, m_gc.gammaMp,
         m_vsm[0].m_vss[0].m_vam[0].getEtad(), d_E, d_Rh, d_I0, d_Iph, d_good);

    cudaMemcpy(h_Rs, d_Rs, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_eta, d_eta, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_E, d_E, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_Rh, d_Rh, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_I0, d_I0, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_Iph, d_Iph, size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_good, d_good, sizeBool, cudaMemcpyDeviceToHost);
    
    cudaFree(d_Rs);
    cudaFree(d_eta);
    cudaFree(d_Voc);
    cudaFree(d_Isc);
    cudaFree(d_Vmp);
    cudaFree(d_Imp);
    cudaFree(d_Tkel);
    cudaFree(d_NsVt);
    cudaFree(d_W01);
    cudaFree(d_W02);
    cudaFree(d_absA0);
    cudaFree(d_absB0);
    cudaFree(d_E);
    cudaFree(d_Rh);
    cudaFree(d_I0);
    cudaFree(d_Iph);
    cudaFree(d_good);
#endif

    printf("calcJ by LM\n");/////////////////t
    for(int i=0; i<numThreads; i++){
        if(h_good[i]==true && h_E[i] < m_gc.EmaxLM){
            // printf("s=%d, l=%d good\n", vsl[i].s, vsl[i].l);//////////////////////////t
            SearchResult sr {vafcLM[i].Isc, vafcLM[i].Voc, vafcLM[i].Imp, vafcLM[i].Vmp,
                             vafcLM[i].Tkel, vafcLM[i].absA0, vafcLM[i].absB0,
                             h_Rs[i], h_eta[i], h_Rh[i], h_I0[i], h_Iph[i], h_E[i]};
            // if(m_gc.sh.haveSearchResult(sr) < 0){ // ヒストリーになかったからここに来てるので
	    m_gc.sh.m_vsr.push_back(sr);  // save a search result in the history
	    // }

	    AdaptiveModel &am {m_vsm[vsl[i].s].m_vss[vsl[i].l].m_vam[0]};

	    double paramsOrig[5];
	    am.get5params(paramsOrig);
	    
            am.set5params(h_Rs[i], h_eta[i], h_Rh[i], h_I0[i], h_Iph[i], vafcLM[i].Tkel);
	    m_vsm[vsl[i].s].refreshMaxMin();
	    double Isk {m_vsm[vsl[i].s].getI(V[vsl[i].k])};
	    J[vsl[i].k][(m_gc.L*vsl[i].s+vsl[i].l)*6+vsl[i].paramNum]
		= (Isk - Is[vsl[i].s][vsl[i].k])/vsl[i].delta;

	    am.set5params(paramsOrig);
        }else{
	    printf("(%d,%d,%d,%d,%g), ", vsl[i].s, vsl[i].l, vsl[i].paramNum, h_good[i], h_E[i]);//////////t
            vsl_calc.push_back(vsl[i]);
        }
    }
    // printf("\n");/////////////////t
    printf("vsl_calc.size()=%zu\n", vsl_calc.size());///////////////////t
    
    free(h_Rs);
    free(h_eta);
    free(h_Voc);
    free(h_Isc);
    free(h_Vmp);
    free(h_Imp);
    free(h_Tkel);
    free(h_NsVt);
    free(h_W01);
    free(h_W02);
    free(h_absA0);
    free(h_absB0);
    free(h_E);
    free(h_Rh);
    free(h_I0);
    free(h_Iph);
    free(h_good);
}

/** 測定データG, T, I, V に最もフィットするパラメータを探索して、それに設定する   ***
 *  出力： m_aG[], m_aT[], m_aIsg[], m_aVsg[]     **********************************/
void StringGroup::paramEstim(double GG[], double TT[], double II[], double VV[], std::string Time[]){
    for(int k=0; k<m_gc.K; k++){
        m_aG[k] = GG[k];
        m_aT[k] = TT[k];
        m_aIsg[k] = II[k];
        m_aVsg[k] = VV[k];
    }
    
    double Eret = m_smInit.setVars(GG, TT);
    if(Eret==std::numeric_limits<double>::infinity()){
        std::cout << "StringGroup::paramEstim, smInit.setVars()=INFINITY, error\n";
        exit(-1);
    }

    double IkStr[GlobalConstants::K];

    for(int k=0; k<m_gc.K; k++){
        m_smInit.getIjunbi(k);
        IkStr[k] = m_smInit.getI(VV[k]);
        // printf("Imeas[%d]=%g, I=%g\n", k, II[k], IkStr[k]*m_gc.S);//////////////////t 
    }

    m_smInit.set_aIk(IkStr);
    
    double bunsi {0.0};
    double bunbo {0.0};
    for(int k=0; k<m_gc.K; k++){
        double x = II[k]-IkStr[k]*m_gc.S;
        bunsi += x*x;
        bunbo += II[k]*II[k];
    }
    m_bunbo = bunbo;
    double E = sqrt(bunsi/bunbo);
    // printf("Initial E=%g\n", E);//////////////////
    
    // m_smInit.print(-1);//////////////////////

    double EminPre = E;
    double EminPreString = E;

    double delta = 0.002;
    double deltaString = 0.001;
    bool finish = false; 
    bool finishString = false;

    for(int s=0; s < m_gc.S; s++){ // 各ストリングsに対して
        double Emin = std::numeric_limits<double>::infinity();
	
        StringModel sm_s {m_gc, 1000.0, 25.0};
        Eret = sm_s.setVars(GG, TT);
        if(Eret==std::numeric_limits<double>::infinity()){
            std::cout << "StringGroup::paramEstim, sm_s.setVars()=INFINITY, error\n";
            exit(-1);
        }
	
        m_vsm.push_back(sm_s);

        for(int l=0; l<m_gc.L; l++){ // 各サブストリングlに対して
            std::cout << "(s, l)=(" << s << ',' << l << ")" << std::endl;
            m_vsm[s].addSS();
            // m_vsm[s].m_vss[l].setVars(GG, TT);////////// 2024/6/8
            m_vsm[s].setVarsVss(GG, TT, l);  // 2024/6/9

            double X[4];
            Emin = ELPSOsearch(X, s, l);

            m_vsm[s].setSS_STCparams(X, l);
            m_vsm[s].setVarsVssGetE(l);

            printf("Emin=%g, EminPre=%g, EminPreString=%g, delta_now=%g, delta=%g, deltaStr_now=%g, deltaString=%g, IscSTC=%g, VocSTC=%g, ImpSTC=%g, VmpSTC=%g\n",
                   Emin, EminPre, EminPreString, 1.0-Emin/EminPre, delta, 1.0-Emin/EminPreString, deltaString, X[0], X[1], X[2]*X[0], X[3]*X[1]);
	    
            // FiveParamsPlus fpp = m_vsm[s].get5paramsPlus(l);
            // fpp.print();

            if(Emin >= (1.0-delta)*EminPre){
                if(Emin >= (1.0-deltaString)*EminPreString){
                    finish = true;
                }else{
                    EminPreString = Emin;
                    finishString = true;
                }
            }

            if(finish) break;

            EminPre = Emin;
	    
            if(finishString){
                finishString = false;
                break;
            }
        }

        m_vsm[s].set_aIk_for(VV);
	
        double Ik[GlobalConstants::K];
        getI(Ik);
	
        for(int k=0; k<m_gc.K; k++){
            m_vsm[s].getIjunbi(k);
            IkStr[k] = m_vsm[s].getI(VV[k]);
            // std::cout << "s=" << s << " k=" << k << " IkStr=" << IkStr[k]
            //           << " Ik=" << Ik[k] << " Imeas,k=" << m_aIsg[k] << std::endl;/////// 
        }

        m_vsm[s].set_aIk(IkStr);

        EminPreString = Emin;
	
        if(finish) break;
    }
}

/** ストリングsのサブストリングlのSTCパラメータIscSTC, VocSTC, ImpSTC, VmpSTCを   ***
 *  Xで決めて、誤差関数Eの値を計算して返す
 *  入力： m_aG[], m_aT[], m_aVsg[], m_gc, m_vsm, m_aIsg, m_smInit
 *  関数呼び出し： StringModel::setSS_STCparams, StringModel::setVars,
 *                 StringModel::getIjunbi, StringModel::getI,
 *                 StringModel.set_aIk, StringModel::get_aIk   **********************/
double StringGroup::getE(double X[4], int s, int l){
    m_vsm[s].setSS_STCparams(X, l);
    // m_vsm[s].m_vss[l].m_am.setSTCparams(X);  // 一行上よりかえって遅くなった 2024/6/8
    // if(m_vsm[s].setVars(m_aG, m_aT)==INFINITY) return INFINITY;
    // if(m_vsm[s].setVarsVss(m_aG, m_aT, l)==INFINITY) return INFINITY;
    // m_vsm[s].m_vss[l].m_am.calcPCS(m_aG, m_aT);
    if(m_vsm[s].setVarsVssGetE(l)==std::numeric_limits<double>::infinity()) return std::numeric_limits<double>::infinity();
    
    double IkStr[GlobalConstants::K];
    
    for(int k=0; k<m_gc.K; k++){
        // m_vsm[s].getIjunbi(k, l);   // これ、ダメ 2024.6.22
        m_vsm[s].getIjunbi(k);
        IkStr[k] = m_vsm[s].getI(m_aVsg[k]);
        // printf("Isg[%d]/S=%g, Istr=%g\n", k, m_aIsg[k]/m_gc.S, IkStr[k]);//////////////////t 
    }
    // m_vsm[s].getI(l, m_aVsg, IkStr);  // かえって遅くなった、不採用

    // m_vsm[s].set_aIk(IkStr);
    
    double bunsi {0.0};
    // double bunbo {0.0};
    for(int k=0; k<m_gc.K; k++){
        double x = m_aIsg[k]-IkStr[k];
        // bunbo += x*x;
        // for(int s1=0; s1<=s; s1++) x -= m_vsm[s1].get_aIk(k);
        for(int s1=0; s1<s; s1++) x -= m_vsm[s1].get_aIk(k);
        x -= m_smInit.get_aIk(k)*(m_gc.S-m_vsm.size());
        bunsi += x*x;
    }
    double E = sqrt(bunsi/m_bunbo);
    // std::cout << "E=" << E << " bunsi=" << bunsi << " bunbo=" << bunbo << std::endl;//////t
    //    printf("E=%g\n", E);//////////////////t

    return E;
}

/*************************     ******************************************************/
double StringGroup::ELPSOsearch(double XX[4], int ss, int ll){
    const int varNum {4}; 
    // const int Np {100};
    const int Np {70};

    double VocSTCss = m_gc.getVocSTCss();
    const double Xmin[] = {0.5*m_gc.IscSTC, 0.5*VocSTCss, 0.4, 0.5};
    const double Xmax[] = {1.2*m_gc.IscSTC, 1.2*VocSTCss, 0.98, 1.0};
    const double Xinit[] = {m_gc.IscSTC, VocSTCss, m_gc.ImpSTC/m_gc.IscSTC, m_gc.VmpSTC/m_gc.VocSTC};

    // printf("Xmin: %g %g %g %g\n", Xmin[0],  Xmin[1],  Xmin[2],  Xmin[3]); 
    // printf("Xmax: %g %g %g %g\n", Xmax[0],  Xmax[1],  Xmax[2],  Xmax[3]);
    // printf("Xinit: %g %g %g %g\n", Xinit[0],  Xinit[1],  Xinit[2]*8.61,  Xinit[3]*37.05);/////////t
    // exit(0);/////////////
    // return;
    
    double X[Np][varNum];
    double P[Np][varNum];  // Personal best
    double Pg[varNum];  // Global best

    double Eval_P[Np];
    for(int i=0; i<Np; i++) Eval_P[i] = std::numeric_limits<double>::infinity();
    double Eval_Pg {std::numeric_limits<double>::infinity()};
    
    double V[Np][varNum];
    for(int i=0; i<Np; i++)
        for(int j=0; j<varNum; j++) V[i][j] = 0.0;

    // int tMax = 1000;
    int tMax = 6;   ////////////////////////////t

    double w {0.9};
    double del_w {(0.9-0.4)/tMax};
    double C1 {2.0};
    double C2 {2.0};

    double a {0.5};
    double del_a = {(0.5-0.1)/tMax};
    double s {0.9};
    double del_s {(0.9-0.4)/tMax};

    std::random_device rd;
    std::default_random_engine engine {rd()};
    std::uniform_real_distribution<double> uniform {0.0, 1.0}; 

    // for(int i=0; i<10; i++){
    // 	std::cout << distribution(engine) << " ";
    // }
    // printf("\n");

    for(int k=0; k<varNum; k++) X[0][k] = Xinit[k];
    
    for(int i=1; i<Np; i++){
        for(int k=0; k<varNum; k++){
            X[i][k] = Xmin[k] +(Xmax[k]-Xmin[k])*uniform(engine);
        }
    }

    // for(int i=0; i<Np; i++){
    // 	printf("##### X[%d][]\n", i);
    // 	for(int k=0; k<varNum; k++){
    // 	    printf("%g ", X[i][k]);
    // 	}
    // 	printf("\n");
    // }

    // for(int i=1; i<Np; i++)
    // 	for(int k=0; k<varNum; k++) P[i][k] = X[i][k];

    // for(int k=0; k<varNum; k++) Pg[k] = X[0][k];

    std::normal_distribution<double> normal {0.0, 1.0};
    std::cauchy_distribution<double> cauchy {0.0, 1.0};

    for(int t=1; ; t++){
        for(int i=0; i<Np; i++){
            double Eval_Xi = getE(X[i], ss, ll);
            // if(i==0){//////////////////////////t
            // 	printf("t=%d, ss=%d, ll=%d, Eval_X0=%g\n", t, ss, ll, Eval_Xi);
            // }

            // double IkStr[GlobalConstants::K];////////////////////t
            // for(int k=0; k<GlobalConstants::K; k++){
            // 	// m_vsm[ss].getIjunbi(k, ll);
            // 	m_vsm[ss].getIjunbi(k);
            // 	IkStr[k] = m_vsm[ss].getI(m_aVsg[k]);
            // }
            // m_vsm[ss].set_aIk(IkStr);
            // // m_vsm[ss].get5paramsPlus(ll).print();
            // m_vsm[ss].print(ll);/////////////////////t
            // exit(0);////////////////////////t

            if(Eval_Xi < Eval_P[i]){
                Eval_P[i] = Eval_Xi;
                for(int k=0; k<varNum; k++) P[i][k] = X[i][k];
            }
            if(Eval_Xi < Eval_Pg){
                Eval_Pg = Eval_Xi;
                for(int k=0; k<varNum; k++) Pg[k] = X[i][k];
            }
        }

        // // Show Eval_Pg
        // printf("# t=%d: Eval_Pg= %.6f,", t, Eval_Pg);
        // for(int k=0; k<varNum; k++)
        //     printf(" Pg[%d]= %.4f", k, Pg[k]);
        // printf("\n");

        if(t == tMax || Eval_Pg < 1.0E-5) break; // 収束条件

        for(int i=0; i<Np; i++){
            for(int k=0; k<varNum; k++){
                V[i][k] = w*V[i][k] +C1*uniform(engine)*(P[i][k]-X[i][k])
                    +C2*uniform(engine)*(Pg[k]-X[i][k]);
            }
        }

        for(int i=0; i<Np; i++){
            for(int k=0; k<varNum; k++){
                X[i][k] += V[i][k];
                if(X[i][k] < Xmin[k]) X[i][k] = Xmin[k];
                if(X[i][k] > Xmax[k]) X[i][k] = Xmax[k];
            }
        }

        // mutation of Pg
        double Pg1[varNum];
        for(int k=0; k<varNum; k++){
            Pg1[k] = Pg[k] +(Xmax[k]-Xmin[k])*normal(engine)*a;
            if(Pg1[k] < Xmin[k]) Pg1[k] = Xmin[k];
            if(Pg1[k] > Xmax[k]) Pg1[k] = Xmax[k];
        }
	
        double Eval_Pg1 = getE(Pg1, ss, ll);
        if(Eval_Pg1 < Eval_Pg){
            Eval_Pg = Eval_Pg1;
            for(int k=0; k<varNum; k++) Pg[k] = Pg1[k];
        }

        for(int k=0; k<varNum; k++){
            Pg1[k] = Pg[k] +(Xmax[k]-Xmin[k])*cauchy(engine)*s;
            if(Pg1[k] < Xmin[k]) Pg1[k] = Xmin[k];
            if(Pg1[k] > Xmax[k]) Pg1[k] = Xmax[k];
        }

        Eval_Pg1 = getE(Pg1, ss, ll);
        if(Eval_Pg1 < Eval_Pg){
            Eval_Pg = Eval_Pg1;
            for(int k=0; k<varNum; k++) Pg[k] = Pg1[k];
        }

        for(int k=0; k<varNum; k++){
            for(int kk=0; kk<varNum; kk++){
                if(kk==k){
                    Pg1[kk] = Xmin[kk]+Xmax[kk]-Pg[kk];
                    if(Pg1[kk] < Xmin[kk]) Pg1[kk] = Xmin[kk];
                    if(Pg1[kk] > Xmax[kk]) Pg1[kk] = Xmax[kk];
                }
                else Pg1[kk] = Pg[kk];
            }

            Eval_Pg1 = getE(Pg1, ss, ll);
            if(Eval_Pg1 < Eval_Pg){
                Eval_Pg = Eval_Pg1;
                for(int j=0; j<varNum; j++) Pg[j] = Pg1[j];
            }
        }

        int e = uniform(engine)*Np;
        int q = uniform(engine)*Np;
        for(int k=0; k<varNum; k++){
            Pg1[k] = Pg[k]+0.5*(X[e][k]-X[q][k]);
            if(Pg1[k] < Xmin[k]) Pg1[k] = Xmin[k];
            if(Pg1[k] > Xmax[k]) Pg1[k] = Xmax[k];
        }

        Eval_Pg1 = getE(Pg1, ss, ll);
        if(Eval_Pg1 < Eval_Pg){
            Eval_Pg = Eval_Pg1;
            for(int k=0; k<varNum; k++) Pg[k] = Pg1[k];
        }

        w -= del_w;
        a -= del_a;
        s -= del_s;

    }

    for(int i=0; i<4; i++)
        XX[i] = Pg[i];

    return Eval_Pg;
}
