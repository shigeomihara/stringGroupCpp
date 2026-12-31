// -*- C++ -*-
/*********************************************************************
 *      searchHistoryAM.cu
 ********************************************************************/
#include "searchHistoryAM.hh"
#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include "PCSData.hh"

/***************** Constructor *****************************/
SearchHistoryAM::SearchHistoryAM(bool haveGPU){
    if(haveGPU) m_fileName = "Dat/searchHistoryAM_GPU.dat";
    else m_fileName = "Dat/searchHistoryAM_NoGPU.dat";
    readFile();
}

// /***************** Constructor *****************************/
// SearchHistoryLM::SearchHistoryLM(){
//     readFile();
// }

/***************** Destructor *****************************/
SearchHistoryAM::~SearchHistoryAM(){
    saveFile();
}

// /***************** Destructor *****************************/
// SearchHistoryLM::~SearchHistoryLM(){
//     saveFile();
// }

/**********************************************************/
void SearchHistoryAM::setSTCValues(float IscSTC, float VocSTC, float ImpSTC, float VmpSTC){
    m_IscSTC_MD = IscSTC;
    m_VocSTC_MD = VocSTC;
    m_ImpSTC_MD = ImpSTC;
    m_VmpSTC_MD = VmpSTC;
}

/**********************************************************/
int SearchHistoryAM::haveSearchResult(SearchResult &sr){
    for(int i=0; i<m_vsr.size(); i++){
	if(m_vsr[i].equal(sr)) return i;
    }
    return -1;
}

/**********************************************************/
double SearchHistoryAM::absDist(SearchResult &sr1, SearchResult &sr2){
    return std::abs(sr1.Isc-sr2.Isc)/m_IscSTC_MD +std::abs(sr1.Voc-sr2.Voc)/m_VocSTC_MD
        +std::abs(sr1.Imp-sr2.Imp)/m_ImpSTC_MD +std::abs(sr1.Vmp-sr2.Vmp)/m_VmpSTC_MD
        +std::abs(sr1.Tkel-sr2.Tkel)/40.0;
}

/**********************************************************/
double SearchHistoryAM::absMaxDist(SearchResult &sr1, SearchResult &sr2){
    double ret {std::abs(sr1.Isc-sr2.Isc)/m_IscSTC_MD};
    double x {std::abs(sr1.Voc-sr2.Voc)/m_VocSTC_MD};
    if(x > ret) ret = x;
    x = std::abs(sr1.Imp-sr2.Imp)/m_ImpSTC_MD;
    if(x > ret) ret = x;
    x = std::abs(sr1.Vmp-sr2.Vmp)/m_VmpSTC_MD;
    if(x > ret) ret = x;
    x = std::abs(sr1.Tkel-sr2.Tkel)/40.0;
    if(x > ret) ret = x;
    
    return  ret;
}

/**********************************************************/
int SearchHistoryAM::nearestSearchResult(SearchResult &sr, double &minAbsDist){
    // printf("m_IscSTC_MD=%g, m_VocSTC_MD=%g, m_ImpSTC_MD=%g, m_VmpSTC_MD=%g\n",
    // 	   m_IscSTC_MD, m_VocSTC_MD, m_ImpSTC_MD, m_VmpSTC_MD);///////////////t
    // exit(0);///////////////////t
    double minDist {std::numeric_limits<double>::infinity()};
    int minIndex {-1};
    for(int i=0; i<m_vsr.size(); i++){
	// double dist {absDist(sr, m_vsr[i])};
	double dist {absMaxDist(sr, m_vsr[i])};
	if(dist < minDist){
	    minDist = dist;
	    minIndex = i;
	}
    }
    minAbsDist = minDist;
    return minIndex;
}

// /**********************************************************/
// int SearchHistoryLM::nearestSearchResult(SearchResultLM &sr, double &minAbsDist){
//     double minDist {std::numeric_limits<double>::infinity()};
//     int minIndex {-1};
//     for(int i=0; i<m_vsr.size(); i++){
// 	double dist {m_vsr[i].absDist(sr)};
// 	if(dist < minDist){
// 	    minDist = dist;
// 	    minIndex = i;
// 	}
//     }
//     minAbsDist = minDist;
//     return minIndex;
// }

// /**********************************************************/
// void SearchHistoryLM::addSearchResult(SearchResultLM &sr){
//     for(int i=0; i<m_vsr.size(); i++){
//         if(m_vsr[i].absDist(sr)==0.0) return;
//     }
//     m_vsr.push_back(sr);
// }
    

/**********************************************************/
bool SearchResult::equal(SearchResult &sr){
    // if(Isc==sr.Isc && Voc==sr.Voc && Imp==sr.Imp
    //    && Vmp==sr.Vmp && Tkel==sr.Tkel
    //    && absA0==sr.absA0 && absB0==sr.absB0){
    // printf("SearchResutl.equal() true: Isc=%g, sr.Isc=%g\n", Isc, sr.Isc);//////////////////////t
    double thresh {1.0e-10};
    if(std::abs(Isc-sr.Isc)<thresh
       && std::abs(Voc-sr.Voc)<thresh
       && std::abs(Imp-sr.Imp)<thresh
       && std::abs(Vmp-sr.Vmp)<thresh
       && std::abs(Tkel-sr.Tkel)<thresh)  // don't care about absA0 and absB0
        return true;
    else return false;
}

// /*********************************************************/
// double SearchResultLM::absDist(SearchResultLM &sr){
//     return std::abs(rVocSTC-sr.rVocSTC) + std::abs(rIscSTC-sr.rIscSTC)
// 	+ std::abs(rVmpSTC-sr.rVmpSTC) + std::abs(rImpSTC-sr.rImpSTC)
// 	+ std::abs(g-sr.g) + std::abs(t-sr.t);
// }

/***************************************************************/
void SearchHistoryAM::readFile(){
    std::fstream fs {m_fileName, std::ios_base::in};
    if(!fs){
	std::cout << "couldn't open '"<< m_fileName << "' for reading" << std::endl;
	return;
    }

    std::string str;
    while(std::getline(fs, str)){
	std::vector<std::string> vStr = PCSData::splitString(str, ',');

	SearchResult sr;
	sr.Isc = stod(vStr[0]);
	sr.Voc = stod(vStr[1]);
	sr.Imp = stod(vStr[2]);
	sr.Vmp = stod(vStr[3]);
	sr.Tkel = stod(vStr[4]);
	sr.absA0 = stod(vStr[5]);
	sr.absB0 = stod(vStr[6]);
	sr.Rs = stod(vStr[7]);
	sr.eta = stod(vStr[8]);
	sr.Rh = stod(vStr[9]);
	sr.I0 = stod(vStr[10]);
	sr.Iph = stod(vStr[11]);
	sr.Emin = stod(vStr[12]);

	m_vsr.push_back(sr);
	m_fileLineNum++;
    }
    printf("SearchHistoryAM::readFile(), file '%s' read. m_fileLineNum=%d\n",
	   m_fileName.c_str(), m_fileLineNum);///////////////////
}

// /***************************************************************/
// void SearchHistoryLM::readFile(){
//     std::fstream fs {m_fileName, std::ios_base::in};
//     if(!fs){
// 	std::cout << "couldn't open '"<< m_fileName << "' for reading" << std::endl;
// 	return;
//     }

//     std::string str;
//     while(std::getline(fs, str)){
// 	std::vector<std::string> vStr = PCSData::splitString(str, ',');

// 	SearchResultLM sr;
// 	sr.rVocSTC = stod(vStr[0]);
// 	sr.rIscSTC = stod(vStr[1]);
// 	sr.rVmpSTC = stod(vStr[2]);
// 	sr.rImpSTC = stod(vStr[3]);
// 	sr.g = stod(vStr[4]);
// 	sr.t = stod(vStr[5]);
// 	sr.Rs = stod(vStr[6]);
// 	sr.eta = stod(vStr[7]);
// 	sr.Iph = stod(vStr[8]);
// 	sr.I0 = stod(vStr[9]);
// 	sr.Rh = stod(vStr[10]);
// 	sr.Emin = stod(vStr[11]);

// 	m_vsr.push_back(sr);
// 	m_fileLineNum++;
//     }
//     printf("SearchHistoryLM::readFile(), file '%s' read.\n",
// 	   m_fileName.c_str());///////////////////
// }

/***************************************************************/
void SearchHistoryAM::saveFile(){
    std::fstream fs {m_fileName, std::ios_base::app};
    fs << std::scientific << std::setprecision(20);
	
    for(int i=m_fileLineNum; i<m_vsr.size(); i++){
	fs << m_vsr[i].Isc << ", " << m_vsr[i].Voc << ", " << m_vsr[i].Imp << ", "
	    << m_vsr[i].Vmp << ", " << m_vsr[i].Tkel << ", " << m_vsr[i].absA0 << ", "
	   << m_vsr[i].absB0 << ", " << m_vsr[i].Rs << ", " << m_vsr[i].eta
	   << ", " << m_vsr[i].Rh << ", " << m_vsr[i].I0 << ", " << m_vsr[i].Iph << ", "
	   << m_vsr[i].Emin <<std::endl; 
    }
    fs.close();
    
    printf("SearchHistoryAM::saveFile(), %zd lines added to file '%s'.\n", m_vsr.size()-m_fileLineNum, m_fileName.c_str());///////////////////
    
    m_fileLineNum = m_vsr.size();
}

// /***************************************************************/
// void SearchHistoryLM::saveFile(){
//     std::fstream fs {m_fileName, std::ios_base::app};
//     fs << std::scientific << std::setprecision(20);
	
//     for(int i=m_fileLineNum; i<m_vsr.size(); i++){
// 	fs << m_vsr[i].rVocSTC << ", " << m_vsr[i].rIscSTC << ", " << m_vsr[i].rVmpSTC << ", "
// 	   << m_vsr[i].rImpSTC << ", " << m_vsr[i].g << ", " << m_vsr[i].t << ", "
// 	   << m_vsr[i].Rs << ", " << m_vsr[i].eta << ", " << m_vsr[i].Iph
// 	   << ", " << m_vsr[i].I0 << ", " << m_vsr[i].Rh << ", "
// 	   << m_vsr[i].Emin <<std::endl; 
//     }
//     fs.close();
//     printf("SearchHistoryLM::saveFile(), %zd lines added to file '%s'.\n", m_vsr.size()-m_fileLineNum, m_fileName.c_str());///////////////////
// }
