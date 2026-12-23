// -*- C++ -*-
/************************************************************************************
 *              PCSData.cu
 ************************************************************************************/
#include <iostream>
#include <fstream>
#include <string>
#include "PCSData.hh"
#include "randDouble.hh"
#include <cmath>
#include <sstream>
#include "myCalendar.hh"

/*************** Constructor *************************/
PCSData::PCSData(GlobalConstants &gc): m_gc(gc){
}

void PCSData::readFile(){
    readFile("Dat/GTIVTime.dat");
}

/*************** 2026.10.11-- ***************************/
void PCSData::readFileSim(std::string fileName){
    std::fstream ifs {fileName, std::ios_base::in};
    if(!ifs){
        std::cout << "couldn't open '" << fileName << "' for reading" << std::endl;
        exit(-1);
    }

    std::string str;

    // read pass one line
    std::getline(ifs, str);
    std::cout << str << std::endl;
    
    while(std::getline(ifs, str)){
        std::vector<std::string> vStr = splitString(str, ',');
        double Ii = stod(vStr[7]); // 7,8 new!!
        double Vi = stod(vStr[8]);
        if(Ii < 10.0 || Vi < 10.0) continue;  // I==0, V==0ÇÃÇ±Ç∆Ç™Ç†ÇÈÇÃÇ≈ÅAì«Ç›îÚÇŒÇ∑
        G.push_back(stod(vStr[1]));
        T.push_back(stod(vStr[2])); 
        I.push_back(Ii); 
        V.push_back(Vi); 
        Time.push_back(vStr[0]); 

        RsSim.push_back(stod(vStr[10])); 
    }

    // for(int i=0; i<3; i++){
    // 	std::cout << i << " " << G[i] << " " << T[i] << " " << I[i] << " " << V[i] << " " << Time[i] << " " << RsSim[i] << std::endl;
    // }
}

/***************************************************/
void PCSData::readFile(std::string fileName){
    std::fstream ifs {fileName, std::ios_base::in};
    if(!ifs){
        std::cout << "couldn't open '" << fileName << "' for reading" << std::endl;
        exit(-1);
    }

    std::string str;
    while(std::getline(ifs, str)){
        // std::cout << str << std::endl;

        std::vector<std::string> vStr = splitString(str, ' ');

        for(int i=0; i<vStr.size(); i++){
            // std::cout << vStr[i] << " ";
            double Ii = stod(vStr[5]);
            double Vi = stod(vStr[7]);
            if(Ii < 10.0 || Vi < 10.0) continue;  // I==0, V==0ÇÃÇ±Ç∆Ç™Ç†ÇÈÇÃÇ≈ÅAì«Ç›îÚÇŒÇ∑

            if(i==1) G.push_back(stod(vStr[i])*1000.0);   // W/m^2íPà Ç…Ç∑ÇÈ
            else if(i==3) T.push_back(stod(vStr[i])); 
            else if(i==5) I.push_back(Ii); 
            else if(i==7) V.push_back(Vi); 
            else if(i==9) Time.push_back(vStr[i]); 
        }
        // std::cout << std::endl;
    }

    // for(int i=0; i<G.size(); i++){
    // 	std::cout << i << " " << G[i] << " " << T[i] << " " << I[i] << " " << V[i] << " " << Time[i] << std::endl;
    // }
}

/** G,T,I,VÇÃÇRÇOì_ïΩãœÇÇ∆ÇÈ   *****************************************************
 *  ÇΩÇæÇµÅAì˙ÇÕÇ‹ÇΩÇ™Ç»Ç¢ÇÊÇ§Ç…Ç∑ÇÈ ***********************************************/
void PCSData::averageGTIV(){
    std::cout << "PCSData::averageGTIV$$ Take 30 average with PCSData::averageGTIV()\n";
    
    std::vector<double> Gave;
    std::vector<double> Tave;
    std::vector<double> Iave;
    std::vector<double> Vave;
    std::vector<std::string> TimeAve;

    int count = 0;
    std::string day, dayNow, TimeNow;
    double Gsum, Tsum, Isum, Vsum;
    
    for(int i=0; i<G.size(); i++){
        if(count==0){
            Gsum = 0.0;
            Tsum = 0.0;
            Isum = 0.0;
            Vsum = 0.0;

            dayNow = (splitString(Time[i], '/'))[2];
            // std::cout << "dayNow=" << dayNow << std::endl;
            TimeNow = Time[i];
        }

        day = (splitString(Time[i], '/'))[2];
        if(day != dayNow){
            if(count >= 20){
                Gave.push_back(Gsum/count);
                Tave.push_back(Tsum/count);
                Iave.push_back(Isum/count);
                Vave.push_back(Vsum/count);
                TimeAve.push_back(TimeNow);
            }

            count = 0;
            Gsum = 0.0;
            Tsum = 0.0;
            Isum = 0.0;
            Vsum = 0.0;

            dayNow = (splitString(Time[i], '/'))[2];
            TimeNow = Time[i];
        }	    
	
        Gsum += G[i];
        Tsum += T[i];
        Isum += I[i];
        Vsum += V[i];

        count++;

        // printf("i=%d count=%d Time=%s TimeNow=%s day=%s G=%g T=%g I=%g V=%g\n", i, count, Time[i], TimeNow, day, G[i], T[i], I[i], V[i]);////////////////////////t 

        if(count == 30){
            Gave.push_back(Gsum/30.0);
            Tave.push_back(Tsum/30.0);
            Iave.push_back(Isum/30.0);
            Vave.push_back(Vsum/30.0);
            TimeAve.push_back(TimeNow);

            // printf("G=%g T=%g I=%g V=%g Time=%s\n", Gave[Gave.size()-1], Tave[Tave.size()-1], Iave[Iave.size()-1], Vave[Vave.size()-1], TimeNow);////////////////////t 

            count = 0;
        }
    }

    G.clear();
    T.clear();
    I.clear();
    V.clear();
    Time.clear();

    G = Gave;
    T = Tave;
    I = Iave;
    V = Vave;
    Time = TimeAve;
}

/******************************* Apr. 9, 2026-- ******************************/
void PCSData::makeSimPCSDataPmax(SimPCSData &sd){
    std::fstream fs {"Dat/GTIVTimeSim.dat", std::ios_base::out};
    fs << std::scientific << std::setprecision(20);

    RandDouble rand(0.0, 1.0);
    for(int i=0; i<10; i++){
        printf("%f\n", rand());
    }
    exit(0);
    
    StringGroup sg(m_gc, 1000.0, 25.0);
    AdaptiveModel* p_am = nullptr;

    std::string timeEvent {"2019/5/7/12:0"};
    // std::string timeEvent {"2019/5/7/9:5"};
    bool beforeEvent {true};
    for(int n=0; n<G.size(); n++){
        printf("%s\n", Time[n].c_str());///////////////////////////
	
        sg.setGT(G[n], T[n]);
        exit(0);///////////////////////////////
	
        if(beforeEvent && Time[n]==timeEvent){
            beforeEvent = false;
            addFault(sg, G[n], T[n]);

            p_am = &(sg.m_vsm[0].m_vss[0].m_vam[0]);
        }
	
        if(beforeEvent == false){
            p_am->set5params(10.0, p_am->getEta(), p_am->getRh(), p_am->getI0(),
                             p_am->getIph());
            // p_am->set5params(0.1, p_am->getEta(), p_am->getRh(), p_am->getI0(),
            // 		     p_am->getIph());
            sg.refreshMaxMin();
            // printf("am.Rs=%g\n", p_am->getRs());///////////////////
        }
	
        double VmpSim, ImpSim;
        sg.getPmax(VmpSim, ImpSim);

        fs << G[n] << ", " << T[n] << ", " << I[n] << ", " << V[n]
           << ", " << Time[n] << ", " << ImpSim << ", " << VmpSim << std::endl;

        // if(n==10) break; //////////////////////////////////
    }
    fs.close();
    printf("file 'Dat/GTIVTimeSim.dat' saved.\n");////////////////////////
}

/******************************* Jul. 30, 2026-- ******************************/
void PCSData::makeSimPCSData05Iph(SimPCSData &sd){
    std::fstream fs {"Dat/GTIVTimeSim.dat", std::ios_base::out};
    fs << std::scientific << std::setprecision(20);

    StringGroup sg(m_gc, 1000.0, 25.0);
    AdaptiveModel* p_am = nullptr;

    // deployFaultCells(sg, 0.5, 1000.0, 25.0);
    deployFaultCells(sg, 0.1, 1000.0, 25.0);
    p_am = &(sg.m_vsm[0].m_vss[0].m_vam[0]);

    stringstream ss {};
    ss << std::scientific << std::setprecision(10);

    ss << "Time, Gmeas, Tmeas, Imeas, Vmeas, ImpSim, VmpSim, IphSim, 0or1\n";
    fs << ss.str();
    std::cout << ss.str();
    
    MyCalendar myCal;

    int n {0};  // current GTIVTime number
    while(true){
        int n1 {getThisDayFinalNum(n)};
        if(n1==0) break;
        // printf("n1=%d\n", n1);

        MyCalendar myCal[10];
        for(int i=0; i<10; i++) myCal[i].set(Time[n]);
        getRandomTimes(myCal);

        MyCalendar myCalEnd[10];
        for(int i=0; i<10; i++){
            myCalEnd[i].set(myCal[i]);
            myCalEnd[i].addMin(15);
            // myCal[i].print();//////////////////
            // myCalEnd[i].print();//////////////////
        }

        MyCalendar cal;
        double IphSim;
        int zeroOne;
        for( ; n<=n1 ; n++){
            sg.setGT(G[n], T[n]);
            IphSim = p_am->getIph();
            
            cal.set(Time[n]);
            
            if(isBetween(cal, myCal, myCalEnd, 10)){
                // printf("%s 1\n", Time[n].c_str());
                zeroOne = 1;
                IphSim *= 0.5;
            }else{
                // printf("%s 0\n", Time[n].c_str());
                zeroOne = 0;
            }

            p_am->set5params(p_am->getRs(), p_am->getEta(), p_am->getRh(), p_am->getI0(),
                             IphSim);
            sg.refreshMaxMin();
	
            double VmpSim, ImpSim;
            sg.getPmax(VmpSim, ImpSim);

            ss.str("");  // clear ss
            ss << Time[n] << ", " << G[n] << ", " << T[n] << ", " << I[n] << ", " << V[n]
               << ", " << ImpSim << ", " << VmpSim << ", " << IphSim << ", " << zeroOne << std::endl;
            fs << ss.str();
            std::cout << ss.str();
        }

        if(n >= G.size()-1) break;
    }
    
    fs.close();
    printf("file 'Dat/GTIVTimeSim.dat' saved.\n");////////////////////////
}

/*************************************************************/
bool PCSData::isBetween(MyCalendar cal, MyCalendar calStart[], MyCalendar calEnd[], int size){
    for(int i=0; i<size; i++){
        if(cal.after(calStart[i]) && cal.before(calEnd[i])) return true;
    }
    return false;
}

/******************************* Jul. 30, 2026-- ******************************/
void PCSData::getRandomTimes(MyCalendar myCal[]){
    RandDouble rand(0.0, 1.0);
    double r[11], s[11], hour[11];
    
    for(int i=0; i<=10; i++){
        r[i] = rand();
        // printf("r[%d]=%f\n", i, r[i]);
    }

    s[0] = r[0];
    for(int i=1; i<=10; i++){
        s[i] = s[i-1]+r[i];
        // printf("s[%d]=%f\n", i, s[i]);
    }

    for(int i=0; i<=10; i++){
        hour[i] = s[i]/s[10]*7.0;  // ÇPÇUéûÅ[ÇXéûÅÅÇVéûä‘
    }

    for(int i=0; i<10; i++){
        myCal[i].set(9, 0);
        myCal[i].addHour(hour[i]);
        // myCal[i].print();
    }
    
}

/******************************* Jul. 30, 2026-- ******************************/
int PCSData::getThisDayFinalNum(int n){
    MyCalendar myCal(Time[n]);
    MyCalendar myCal1;

    for(int i=n+1; i<G.size(); i++){
        myCal1.set(Time[i]);
        if(myCal1.tm_mday != myCal.tm_mday) return i-1;
    }
    return 0;
}

/******************************* Jul. 16, 2026-- ******************************/
void PCSData::makeSimPCSData05(SimPCSData &sd){
    std::fstream fs {"Dat/GTIVTimeSim.dat", std::ios_base::out};
    fs << std::scientific << std::setprecision(20);

    StringGroup sg(m_gc, 1000.0, 25.0);
    AdaptiveModel* p_am = nullptr;

    deployFaultCells(sg, 0.7, 1000.0, 25.0);
    p_am = &(sg.m_vsm[0].m_vss[0].m_vam[0]);

    double finalRate {100.0};
    // double rate {std::exp(std::log(finalRate)/G.size())};
    // double rate {std::exp(std::log(finalRate)/(60*7*3))}; // ÇRì˙Ç≈åJÇËï‘Ç∑
    double rate {std::exp(std::log(finalRate)/(60*7*1))}; // 1ì˙Ç≈åJÇËï‘Ç∑
    // printf("rate=%g, pow(rate, N)=%g\n", rate, std::pow(rate, G.size()));

    stringstream ss {};
    ss << std::scientific << std::setprecision(10);

    ss << "Time, Gmeas, Tmeas, Imeas, Vmeas, ImpSim, VmpSim, Rs, RsSim, mul\n";
    fs << ss.str();
    std::cout << ss.str();

    // tmporary
    int nTest {9301};
    int nTest1 {11000};
    
    double mul {1.0};
    bool ikkai {false};
    for(int n=0; n<G.size(); n++){
        // printf("%s\n", Time[n].c_str());///////////////////////////
        sg.setGT(G[n], T[n]);

        double Rs {p_am->getRs()};
        double RsSim {Rs*mul};
        p_am->set5params(RsSim, p_am->getEta(), p_am->getRh(), p_am->getI0(),
                         p_am->getIph());
        sg.refreshMaxMin();
	
        double VmpSim, ImpSim;
        sg.getPmax(VmpSim, ImpSim);

        ss.str("");  // clear ss
        ss << Time[n] << ", " << G[n] << ", " << T[n] << ", " << I[n] << ", " << V[n]
           << ", " << ImpSim << ", " << VmpSim << ", " << Rs << ", " << RsSim
           << ", " << mul << std::endl;
        fs << ss.str();
        std::cout << ss.str();

        if(n<nTest){
            mul *= rate;
            if (mul >= 100) mul = 1.0;
        }else{
            if(n>=nTest1 && ikkai==false){
                mul *= rate;
                if (mul >= 100){
                    mul = 1.0;
                    ikkai = true;
                }
            }else{
                mul = 1.0;
            }
        }
            
        // if(n==10) break; //////////////////////////////////
    }
    fs.close();
    printf("file 'Dat/GTIVTimeSim.dat' saved.\n");////////////////////////
}

/******************************* Jul. 16, 2026-- ******************************/
void PCSData::makeSimPCSData05RsValue(SimPCSData &sd){
    std::fstream fs {"Dat/GTIVTimeSim.dat", std::ios_base::out};
    fs << std::scientific << std::setprecision(20);

    StringGroup sg(m_gc, 1000.0, 25.0);
    AdaptiveModel* p_am = nullptr;

    deployFaultCells(sg, 0.7, 1000.0, 25.0);
    p_am = &(sg.m_vsm[0].m_vss[0].m_vam[0]);

    double finalValue {1.0};
    double initialValue {1.0e-10};
    // double rate {std::exp(std::log(finalRate)/G.size())};
    double rate {std::exp(std::log(finalValue/initialValue)/(60*7*3))}; // ÇRì˙Ç≈åJÇËï‘Ç∑
    // double rate {std::exp(std::log(finalRate)/(60*7*1))}; // 1ì˙Ç≈åJÇËï‘Ç∑
    // printf("rate=%g, pow(rate, N)=%g\n", rate, std::pow(rate, G.size()));

    stringstream ss {};
    ss << std::scientific << std::setprecision(10);

    ss << "Time, Gmeas, Tmeas, Imeas, Vmeas, Imp, Vmp, ImpSim, VmpSim, Rs, RsSim\n";
    fs << ss.str();
    std::cout << ss.str();

    double RsSim {initialValue};
    for(int n=0; n<G.size(); n++){
        // printf("%s\n", Time[n].c_str());///////////////////////////
        sg.setGT(G[n], T[n]);

        sg.refreshMaxMin();
	
        double Vmp, Imp;
        sg.getPmax(Vmp, Imp);
        
        double Rs {p_am->getRs()};
        p_am->set5params(RsSim, p_am->getEta(), p_am->getRh(), p_am->getI0(),
                         p_am->getIph());
        sg.refreshMaxMin();
	
        double VmpSim, ImpSim;
        sg.getPmax(VmpSim, ImpSim);

        ss.str("");  // clear ss
        ss << Time[n] << ", " << G[n] << ", " << T[n] << ", " << I[n] << ", " << V[n]
           << ", " << Imp<< ", " << Vmp<< ", " << ImpSim << ", " << VmpSim << ", "
           << Rs << ", " << RsSim
           << std::endl;
        fs << ss.str();
        std::cout << ss.str();

        RsSim *= rate;
        if (RsSim > finalValue){
            RsSim = initialValue;
        }
    }
    fs.close();
    printf("file 'Dat/GTIVTimeSim.dat' saved.\n");////////////////////////
}

/******************************* Jul. 16, 2026-- ******************************/
void PCSData::makeSimPCSData05RsValue1patu(SimPCSData &sd){
    std::fstream fs {"Dat/GTIVTimeSim.dat", std::ios_base::out};
    fs << std::scientific << std::setprecision(20);

    StringGroup sg(m_gc, 1000.0, 25.0);
    AdaptiveModel* p_am = nullptr;

    deployFaultCells(sg, 0.7, 1000.0, 25.0);
    p_am = &(sg.m_vsm[0].m_vss[0].m_vam[0]);

    double finalValue {1.0};
    double initialValue {1.0e-10};
    // double rate {std::exp(std::log(finalRate)/G.size())};
    double rate {std::exp(std::log(finalValue/initialValue)/(60*7*3))}; // ÇRì˙Ç≈åJÇËï‘Ç∑
    // double rate {std::exp(std::log(finalRate)/(60*7*1))}; // 1ì˙Ç≈åJÇËï‘Ç∑
    // printf("rate=%g, pow(rate, N)=%g\n", rate, std::pow(rate, G.size()));

    // printf("%s\n", Time[9301].c_str());
    // exit(0);/////////////////

    MyCalendar myCal_1patu_start;
    std::string str {"2019/5/24/11:21"};
    myCal_1patu_start.set(str);
    
    MyCalendar myCal_1patu;
    str = "2019/5/27/8:00";
    myCal_1patu.set(str);
    // myCal_1patu.print();

    stringstream ss {};
    ss << std::scientific << std::setprecision(10);

    ss << "Time, Gmeas, Tmeas, Imeas, Vmeas, Imp, Vmp, ImpSim, VmpSim, Rs, RsSim\n";
    fs << ss.str();
    std::cout << ss.str();

    double RsSim {initialValue};
    bool first {true};
    bool done {false};
    for(int n=0; n<G.size(); n++){
    // for(int n=G.size()/16*13; n<G.size(); n++){
        // printf("%s\n", Time[n].c_str());///////////////////////////
        MyCalendar myCal;
        myCal.set(Time[n]);
        // myCal.print();
            
        sg.setGT(G[n], T[n]);

        sg.refreshMaxMin();
	
        double Vmp, Imp;
        sg.getPmax(Vmp, Imp);

        double Rs {p_am->getRs()};
        p_am->set5params(RsSim, p_am->getEta(), p_am->getRh(), p_am->getI0(),
                         p_am->getIph());
        sg.refreshMaxMin();
	
        double VmpSim, ImpSim;
        sg.getPmax(VmpSim, ImpSim);

        ss.str("");  // clear ss
        ss << Time[n] << ", " << G[n] << ", " << T[n] << ", " << I[n] << ", " << V[n]
           << ", " << Imp<< ", " << Vmp<< ", " << ImpSim << ", " << VmpSim << ", "
           << Rs << ", " << RsSim
           << std::endl;
        fs << ss.str();
        std::cout << ss.str();

        if(myCal.before(myCal_1patu_start)){
            // printf("before\n");//////////
            RsSim *= rate;
            if (RsSim > finalValue){
                RsSim = initialValue;
            }
        }else{
            if(first){
                // printf("first\n");//////////////////////
                RsSim = initialValue;
                first = false;
            }else if(myCal.after(myCal_1patu) && done==false){
                // printf("after\n");//////////////////////
                RsSim *= rate;
                if (RsSim > finalValue){
                    RsSim = initialValue;
                    done = true;
                }
            }
        }
    }
    fs.close();
    printf("file 'Dat/GTIVTimeSim.dat' saved.\n");////////////////////////
}

/***************** Jul. 22, 2026-- ************************/
void PCSData::deployFaultCells(StringGroup &sg, double rate, const double G, const double T){
    double x {pow(rate, 1.0/3.0)};
    int faultStringNum {static_cast<int>(m_gc.S*x)};
    int faultSubstringNum {static_cast<int>(m_gc.L*x)};
    int faultCellNum {static_cast<int>(m_gc.Ns_sub*x)};
    // printf("x=%g, faultStringNum=%d, faultSubstringNum=%d, faultCellNum=%d, \n",
    //        x, faultStringNum, faultSubstringNum, faultCellNum);

    AdaptiveModel am(m_gc, G, T);
    Substring ss(m_gc, G, T);
    ss.addAM(am, faultCellNum);
    StringModel sm(m_gc, G, T);
    sm.addSS(ss, faultSubstringNum);
    sg.addSM(sm, faultStringNum);
}

/****************************************************************/
void PCSData::addFault(StringGroup &sg, const double G, const double T){
    AdaptiveModel am(m_gc, G, T);
    Substring ss(m_gc, G, T);
    ss.addAM(am, 1);
    StringModel sm(m_gc, G, T);
    sm.addSS(ss, 1);
    sg.addSM(sm, 1);

    // // Broken or deteriorated cells, substrings, strings
    // AdaptiveModel am(m_gc, G, T);
    // Substring ss(m_gc, G, T);
    // ss.addAM(am, 10);
    // StringModel sm(m_gc, G, T);
    // sm.addSS(ss, 3*7);
    
    // sg.addSM(sm, 20);

    // AdaptiveModel &amx {sg.m_vsm[0].m_vss[0].m_vam[0]};
    // amx.set5params(0.1, amx.getEta(), amx.getRh(), amx.getI0(),
    // 		   amx.getIph());
}

/********    ï∂éöóÒstrÇï∂éöcÇ≈ï™äÑÇ∑ÇÈ òAë±ÇµÇΩcÇÕÇ–Ç∆Ç¬Ç∆Ç›Ç»Ç∑    ***************/
std::vector<std::string> PCSData::splitString(std::string str, char c){
    std::vector<std::string> ret;

    unsigned int i0 = 0;
    bool final = false;
    
    while(true){
        int i1 = str.find_first_of(c, i0);

        if(i0==i1){   // ç≈èâÇÃï∂éöÇ™ÉXÉyÅ[ÉX
            i0 = i1+1;
            continue;
        }else if(i1 == std::string::npos){
            i1 = str.size();
            final = true;
        }
	
        std::string subStr {str, i0, i1-i0};
        ret.push_back(subStr);
	
        // std::cout << "i0= " << i0 << " i1= " << i1 << " " << subStr << std::endl;

        i0 = i1+1;

        if(final) break;
    }

    return ret;
}
