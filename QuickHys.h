// ============================================================================
//  QuickHys.h
// ============================================================================

#ifndef QUICKHYS_H
#define QUICKHYS_H

#include <UniaxialMaterial.h>
#include <OPS_Stream.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>

class QuickHys : public UniaxialMaterial {
public:

    // Constructor
    QuickHys();

    // Full trilinear constructor 
    QuickHys(int tag,
        double f1p, double d1p, double f2p, double d2p, double f3p, double d3p,
        double f1n, double d1n, double f2n, double d2n, double f3n, double d3n,
        double alpha, double beta, double gamma, double eta);

    // Bilinear constructor 
    QuickHys(int tag,
        double f1p, double d1p, double f2p, double d2p,
        double f1n, double d1n, double f2n, double d2n,
        double alpha, double beta, double gamma, double eta);

    ~QuickHys() override;

    // ---- required UniaxialMaterial interface --------------------------------
    int    setTrialStrain(double strain, double strainRate = 0.0) override;
    double getStress() override;
    double getTangent() override;
    double getStrain() override;
    double getInitialTangent() override;
    int    commitState() override;
    int    revertToLastCommit() override;
    int    revertToStart() override;

    UniaxialMaterial* getCopy() override;

    void Print(OPS_Stream& s, int flag = 0) override;

    int sendSelf(int commitTag, Channel& theChannel) override;
    int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker) override;

private:

    // ---- helpers ------------------------------------------------------------
    void   setup();                        
    double damageIndex() const;
    static double safeSlope(double f1, double f2, double d1, double d2,
        double fallback);

    // backbone
    double posBackForce(double d) const;
    double negBackForce(double d) const;
    double posBackTangent(double d) const;
    double negBackTangent(double d) const;

    // 
    void posInterior(double s, double D, double sdeg, double xP, double xN,
        double& f, double& k, double& dNu, int& ind);
    void negInterior(double s, double D, double sdeg, double xP, double xN,
        double& f, double& k, double& dPu, int& ind);

    // ---- material parameters ------------------------------------------------
    double f1p, d1p, f2p, d2p, f3p, d3p;  
    double f1n, d1n, f2n, d2n, f3n, d3n;   
    double alpha;                          
    double beta;                           
    double gamma;                          
    double eta;                           

    // ---- derived / numerical constants --------------------------------------
    double energyU;          
    double gamma_min;        
    double residualStrength; 
    double kResP, kResN;     
    bool   bilinP, bilinN;   
    bool   valid;            

    // ---- committed state ----------------------------------------------------
    double CdMax, CdMin;     
    double Cenergy;          
    double Cdmg;             
    double CdPu, CdNu;       
    double Cdisp, Cfs, Cks;  
    int    CloadIndicator;   
    int    CloadDir;        
    bool   CminorLeg;        
    bool   CdmgPending;      

    // ---- trial state --------------------------------------------------------
    double TdMax, TdMin;
    double Tenergy;
    double TdPu, TdNu;
    double Tdisp, Tfs, Tks;
    int    TloadIndicator;
    int    Tenv;             
};

#endif // QUICKHYS_H
