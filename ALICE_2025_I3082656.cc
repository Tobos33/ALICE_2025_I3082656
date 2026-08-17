// -*- C++ -*-
#include "Rivet/Analysis.hh"
#include "Rivet/Analyses/AliceCommon.hh"
#include "Rivet/Projections/PrimaryParticles.hh"
#include "Rivet/Projections/ChargedFinalState.hh"
#include "Rivet/Projections/EventMixingFinalState.hh"
#include "Rivet/Projections/CentralityProjection.hh"
#include <cmath>

namespace Rivet {


  /// @brief Add a short analysis description here
  class ALICE_2025_I3082656 : public Analysis {
  public:

    /// Constructor
    RIVET_DEFAULT_ANALYSIS_CTOR(ALICE_2025_I3082656);


    /// @name Analysis methods
    /// @{

    /// @brief Calculate angular distance between particles,
    /// return index of corresponding discrete bin
    double disCPhi(double a1, double a2, double MinBin = -1.408300, double MaxBin = 4.874885) const {
      double diff = a1 - a2;
      while (diff < MinBin)               diff += 2*M_PI;
      while (diff > MaxBin)                diff -= 2*M_PI;
      return diff;
    }

    double discY(double y1, double y2) {
      double diff = y1 - y2;
      return diff;
    }
    
     int profileIndex(vector<double> cBins, double c) {
      int index = 0;
      if(c<0.17) return 0; //high multiplicity trigger
      //else if(c>99.99) return cBins.size() - 2;
      else {
          for (size_t i = 1; i < cBins.size() - 1; i++) { //all the other bins (min bias)
            if (c > cBins[i] && c <= cBins[i + 1]) {
              index = i;
              break;
            }
          }
      }

      return index;
    }


    /// Book histograms and initialise projections before the run
    void init() {
      const double ymax = 0.5;
      const double pTmin = 0.2; // GeV
      const double pTmax = 2.5; //GeV

      // Trigger projection.
      declare(ALICE::V0AndTrigger(), "V0-AND");
      
      
      // Declare centrality projection
      declareCentrality(ALICE::V0MMultiplicity(), "ALICE_2015_CENT_PP", "V0M", "V0M"); 
      // Charged tracks used to manage the mixing observable.
      ChargedFinalState cfsMult(Cuts::absrap < ymax);//rapidity cut
      
      declare(cfsMult, "CFSMult");
    
      //multiplicity/centrality bins  
      //highmult
    multiplicityBins = {0.,0.,1.,5.,10.,20.,30.,40.,50.,60.,70.,80.,90.,100.};
    //lowmult
    //multiplicityBins = {40.,50.,60.,70.,80.,90.,100.};
      // Primary particles.
      PrimaryParticles pp({Rivet::PID::PIPLUS, Rivet::PID::KPLUS,
	      Rivet::PID::K0S, Rivet::PID::K0L, Rivet::PID::PROTON,
	      Rivet::PID::NEUTRON, Rivet::PID::LAMBDA, Rivet::PID::SIGMAMINUS,
       	Rivet::PID::SIGMAPLUS, Rivet::PID::XIMINUS, Rivet::PID::XI0,
	      Rivet::PID::OMEGAMINUS, Rivet::PID::PHI},
        Cuts::absrap < ymax && Cuts::pT > pTmin*GeV && Cuts::pT < pTmax*GeV);
      declare(pp,"APRIM");

      // The event mixing projection
      declare(EventMixingFinalState(cfsMult, pp, 5, 0, 100, 10, defaultWeightIndex()),"EVM");
      // The particle pairs.
      pid = {{211, 211}, {211, -211}, {321, 321}, {321, -321}, {2212, 2212}, {2212, -2212}};
      // The differing pT cuts per pair, in GeV.
      pTcuts = {0.2, 0.2, 0.5, 0.5, 0.5, 0.5};  
        
      // Resize the outer vectors to hold all particle pair types.
      ratioCP.resize(6);
      ratioCR.resize(6);
      signal.resize(6);
      background.resize(6); 
      ratioCP_DY.resize(6);
      ratioCR_DY.resize(6);
      signal_DY.resize(6);
      background_DY.resize(6); 
      nsp.resize(6);
      nmp.resize(6);
      Npart.resize(6);
      background2D.resize(6);
      signal2D.resize(6);
      ratioCP_2D.resize(6);
      ratioCR_2D.resize(6);

      Nev.resize(13);
      for (int i = 0; i < 13; ++i) {
        //Number of events for probability density
        book(Nev[i],"TMP/Nev_M"+std::to_string(i));
      }
          

      
      
      for (int id = 0; id < 6; ++id) {
        // Resize all the analysis object containers to right size.
        ratioCP[id].resize(13);
        ratioCR[id].resize(13);
        signal[id].resize(13);
        background[id].resize(13);
        ratioCP_DY[id].resize(13);
        ratioCR_DY[id].resize(13);
        signal_DY[id].resize(13);
        background_DY[id].resize(13);
        nsp[id].resize(13);
        nmp[id].resize(13);
        Npart[id].resize(13);
        background2D[id].resize(13);
        signal2D[id].resize(13);
        ratioCP_2D[id].resize(13);
        ratioCR_2D[id].resize(13);

      
        for (int imult = 0; imult < 13; ++imult) {
          // The ratio plots.
          book(ratioCP[id][imult], 79 + id, 1, imult+1);
          book(ratioCR[id][imult], 85 + id, 1, imult+1);

          // Signal and mixed background should not be displayed.
          book(signal[id][imult], "TMP/signal_d" + std::to_string(79 + id)+"-x01-y"+ std::to_string(imult+1), refData(79 + id, 1, imult+1));
          book(background[id][imult], "TMP/background_d" + std::to_string(79 + id)+"-x01-y"+ std::to_string(imult+1), refData(79 + id, 1, imult+1));
          
          //DeltaY histograms (they are not in HepData)
          book(ratioCP_DY[id][imult], "Y/d" + std::to_string(79 + id)+"-x01-y"+ std::to_string(imult+1)+"-CP-DeltaY", 15, -1.034483e+00, 1.034483e+00);
          book(ratioCR_DY[id][imult], "Y/d" + std::to_string(79 + id)+"-x01-y"+ std::to_string(imult+1)+"-CR-DeltaY",  15, -1.034483e+00, 1.034483e+00);
          book(signal_DY[id][imult], "TMP/signal_DY_d" + std::to_string(79 + id*13 + imult)+"-x01-y"+ std::to_string(imult+1)+"-CR-DeltaY", 15, -1.034483e+00, 1.034483e+00);
          book(background_DY[id][imult], "TMP/background_DY_d" + std::to_string(79 + id*13 + imult)+ "-x01-y"+ std::to_string(imult+1)+"-CR-DeltaY", 15, -1.034483e+00, 1.034483e+00);
          
          // Number of signal and mixed pairs for normalization.
          book(nsp[id][imult],"TMP/nsp_d" + std::to_string(79 + id)+"-x01-y"+ std::to_string(imult+1));
          book(nmp[id][imult],"TMP/nmp_d" + std::to_string(79 + id)+"-x01-y"+ std::to_string(imult+1));
          
          //Number of particles of given type for normalization of probability tensity
          book(Npart[id][imult],"TMP/Npart_d" + std::to_string(79 + id)+"-x01-y"+ std::to_string(imult+1));
          
          //2D histograms (cannot be done by refData)
          book(background2D[id][imult], "TMP/background2D_d" + std::to_string(1+id*13 + imult)+"-x01-y01", 29, -1.408300e+00, 4.874885e+00, 15, -1.034483e+00, 1.034483e+00);
          book(signal2D[id][imult], "TMP/signal2D_d"+ std::to_string(1+id*13 + imult)+"-x01-y01", 29, -1.408300e+00, 4.874885e+00, 15, -1.034483e+00, 1.034483e+00);
          book(ratioCP_2D[id][imult], "2D_Cp/d"+ std::to_string(1+id*13 + imult)+"-x01-y01_CP", 29, -1.408300e+00, 4.874885e+00, 15, -1.034483e+00, 1.034483e+00);
          book(ratioCR_2D[id][imult], "d"+ std::to_string(1+id*13 + imult)+"-x01-y01", 29, -1.408300e+00, 4.874885e+00, 15, -1.034483e+00, 1.034483e+00);
        }
      }      
    }


    void fillParticle(const Particle& p1, vector<vector<CounterPtr>>& npart, int index)
    {
      
     // Figure out which pid pair we are looking at.
      int iPair = -1;
      for (int i = 0, N = pid.size(); i < N; ++i) {
        if (pid[i].second == p1.pid()) {
          iPair = i;
          break;
        }
      }
      // If the pair is not in the analysis, don't fill anything.
      if (iPair < 0) return;
      
       if (p1.pT() < pTcuts[iPair]) return;
       npart[iPair][index]->fill();
    }


    void fillPair(const Particle& p1, const Particle& p2, vector<vector<Histo1DPtr>>& histosPhi, vector<vector<Histo1DPtr>>& histosY, vector<vector<Histo2DPtr>>& histos2D, vector<vector<CounterPtr>>& sow, int index) 
    {
	    if (isSame(p1,p2)) return;
      // Figure out which pid pair we are looking at.
      int iPair = -1;
      for (int i = 0, N = pid.size(); i < N; ++i) {
        if (pid[i].first == p1.pid() && pid[i].second == p2.pid()) { //(+ +) and (+ -) pairs
          iPair = i;
          break;
        }
        else if(pid[i].second>0 && pid[i].first>0 && -pid[i].first == p1.pid() && -pid[i].second == p2.pid()){ //(- -) pairs <-- automatically added to (+ +)
          iPair = i;
          break;
        }
      }
      // If the pair is not in the analysis, don't fill anything.
      if (iPair < 0) return;
      // Apply min pT cuts, varies for different species.
      if (p1.pT() < pTcuts[iPair] || p2.pT() < pTcuts[iPair]) return;

      //fill DeltaPhi histogram
      double d_phi = disCPhi(p1.phi(), p2.phi());
      histosPhi[iPair][index]->fill(d_phi);

      //fill DeltaY histogram
      double d_y = discY(p2.rap(), p1.rap());
      histosY[iPair][index]->fill(d_y);

      //fill 2D histogram
      histos2D[iPair][index]->fill(d_phi, d_y);

      //fill counter
      sow[iPair][index]->fill();
    }




    /// Perform the per-event analysis
    void analyze(const Event& event) {
      if (!apply<ALICE::V0AndTrigger>(event, "V0-AND")()) return;

      // Prepare centrality projection and value
      const CentralityProjection& centrProj = apply<CentralityProjection>(event, "V0M");
      double centr = centrProj();
      // Veto event for too large centralities since those are not used
      // in the analysis at all
      if ( (centr < 0.) || (centr > 100.)) vetoEvent;

    //get the multilicity bin number (index for the tables)
      int index = profileIndex(multiplicityBins,centr);
      Nev[index]->fill();
      // The projections for signal and mixed event background.
      const PrimaryParticles& pp =
        apply<PrimaryParticles>(event,"APRIM");
      const EventMixingFinalState& evm =
        apply<EventMixingFinalState>(event, "EVM");


      // Test if we have enough mixing events available to continue.
      if (!evm.hasMixingEvents()) return;


      for (const Particle& p1 : pp.particles()) {
          //Fill particle counter
          fillParticle(p1,Npart, index);
      
	      // First do the signal histograms.
        for (const Particle& p2 : pp.particles()){
          fillPair(p1, p2, signal,signal_DY, signal2D, nsp, index);
        }

        // Then do the background
        for (const Particle& p2 : evm.particles()){
          fillPair(p1, p2, background, background_DY, background2D, nmp, index);
        }
      }
      
    }


    /// Normalise histograms etc., after the run
    void finalize() {
     for (int pid = 0; pid < 6; ++pid)
      for (int index = 0; index < 13; ++index) {
        //normalization of signal histograms
        double sc = nmp[pid][index]->sumW() / nsp[pid][index]->sumW();

        signal[pid][index]->scaleW(sc);
        signal_DY[pid][index]->scaleW(sc);
        signal2D[pid][index]->scaleW(sc);

        //divide signal by background to get correlation function
        divide(signal[pid][index],background[pid][index],ratioCP[pid][index]);
        divide(signal_DY[pid][index],background_DY[pid][index],ratioCP_DY[pid][index]);
        divide(signal2D[pid][index],background2D[pid][index],ratioCP_2D[pid][index]);
                
        //getting probability density definition
        double Na=Npart[pid][index]->sumW()/Nev[index]->sumW();

        //filling ratioCR histograms with proper normalization
        for(unsigned int ibin=1;ibin<ratioCP[pid][index]->numBins()+1;++ibin){
            //Delta-phi
            double value=ratioCP[pid][index]->bin(ibin).raw().val()-1;
            //normalization
            value*=Na/(2*M_PI);
            std::pair<double, double> error=ratioCP[pid][index]->bin(ibin).raw().err(); //set err or sqrt(err)?
            error.first*=Na/(2*M_PI);
            error.second*=Na/(2*M_PI);
            ratioCR[pid][index]->bin(ibin).set(value, error);
        }
        
       for(unsigned int ibin=1;ibin<ratioCP_DY[pid][index]->numBins()+1;++ibin){
            //Delta-Rapidity
            double value=ratioCP_DY[pid][index]->bin(ibin).raw().val()-1;
            //normalization
            value*=Na/(2*M_PI);
            std::pair<double, double>  error=ratioCP_DY[pid][index]->bin(ibin).raw().err(); //set err or sqrt(err)?
            error.first*=Na/(2*M_PI);
            error.second*=Na/(2*M_PI);
            ratioCR_DY[pid][index]->bin(ibin).set(value, error);
         }
        
        for(unsigned int k = 1; k < ratioCP_2D[pid][index]->numBinsX()+1; ++k){
          for(unsigned int j = 1; j < ratioCP_2D[pid][index]->numBinsY()+1; ++j){
            //2D histograms
            double value = ratioCP_2D[pid][index]->bin(k,j).raw().val() - 1;
            //normalization
            value *= Na/(2*M_PI);
            std::pair<double, double>  error=ratioCP_2D[pid][index]->bin(k,j).raw().err(); //set err or sqrt(err)?
            error.first*=Na/(2*M_PI);
            error.second*=Na/(2*M_PI);
            //If Bin.val=none or infinity, set value=0 in order to be able to plot it as TH2F in root
            if(!std::isfinite(value)){
              value = 0.0;
              error.first=0.0;
              error.second=0.0;
            } 
            ratioCR_2D[pid][index]->bin(k,j).set(value, error);
          }
        }  
      }
      
        
    }

    /// @}


    /// Analysis variables.
    vector<double> multiplicityBins;


    vector<vector<Histo2DPtr>> background2D;
    vector<vector<Histo2DPtr>> signal2D;
    vector<vector<Estimate2DPtr>> ratioCP_2D;
    vector<vector<Estimate2DPtr>> ratioCR_2D;

    
    vector<pair<int, int> > pid;
    vector<double> pTcuts;
    vector<vector<Histo1DPtr>> signal;
    vector<vector<Histo1DPtr>> background;
    vector<vector<Histo1DPtr>> signal_DY;
    vector<vector<Histo1DPtr>> background_DY;
    vector<vector<Estimate1DPtr>> ratioCR;
    vector<vector<Estimate1DPtr>> ratioCR_DY;
    vector<vector<Estimate1DPtr>> ratioCP;
    vector<vector<Estimate1DPtr>> ratioCP_DY;
 
    //normalization of the correlation function
    vector<vector<CounterPtr>> nsp;
    vector<vector<CounterPtr>> nmp;
     
    //Nav normalization
    vector<CounterPtr> Nev;
    vector<vector<CounterPtr>> Npart;

    /// @}

  };


    

  RIVET_DECLARE_PLUGIN(ALICE_2025_I3082656);

}
