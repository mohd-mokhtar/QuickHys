// ============================================================================
//  QuickHys.cpp
// ============================================================================

#include "QuickHys.h"
#include <cmath>
#include <algorithm>
#include <elementAPI.h>
#include <OPS_Globals.h>

// ------------------------------------------------------------
// OpenSees material registration
// ------------------------------------------------------------
void* OPS_QuickHys() {
    // remaining arguments include the tag: 1 + 12 or 1 + 16
    if (OPS_GetNumRemainingInputArgs() < 13) {
        opserr << "WARNING: insufficient arguments\n"
            << "  trilinear: uniaxialMaterial QuickHys tag "
            << "f1p d1p f2p d2p f3p d3p f1n d1n f2n d2n f3n d3n "
            << "alpha beta gamma eta\n"
            << "  bilinear : uniaxialMaterial QuickHys tag "
            << "f1p d1p f2p d2p f1n d1n f2n d2n "
            << "alpha beta gamma eta\n";
        return nullptr;
    }

    int tag;
    int numData = 1;
    if (OPS_GetIntInput(&numData, &tag) != 0) {
        opserr << "ERROR: Invalid material tag for QuickHys.\n";
        return nullptr;
    }

    const int nRemaining = OPS_GetNumRemainingInputArgs();
    double data[16];

    // ---- trilinear: 16 backbone values --------------------------------------
    if (nRemaining >= 16) {
        numData = 16;
        if (OPS_GetDoubleInput(&numData, data) != 0) {
            opserr << "ERROR: Invalid material parameters for QuickHys.\n";
            return nullptr;
        }
        return new QuickHys(tag,
            data[0], data[1], data[2], data[3],
            data[4], data[5], data[6], data[7],
            data[8], data[9], data[10], data[11],
            data[12], data[13], data[14], data[15]);
    }

    // ---- bilinear: 12 backbone values -----------------
    if (nRemaining == 12) {
        numData = 12;
        if (OPS_GetDoubleInput(&numData, data) != 0) {
            opserr << "ERROR: Invalid material parameters for QuickHys.\n";
            return nullptr;
        }
        return new QuickHys(tag,
            data[0], data[1], data[2], data[3],
            data[4], data[5], data[6], data[7],
            data[8], data[9], data[10], data[11]);
    }

    opserr << "WARNING QuickHys: expected 12 (bilinear) or 16 (trilinear) "
        << "backbone values after the tag, got " << nRemaining << ".\n";
    return nullptr;
}

// ------------------------------------------------------------
// Constructors
// ------------------------------------------------------------
QuickHys::QuickHys()
    : UniaxialMaterial(0, 0),
    f1p(1.0), d1p(1.0), f2p(1.0), d2p(2.0), f3p(1.0), d3p(3.0),
    f1n(-1.0), d1n(-1.0), f2n(-1.0), d2n(-2.0), f3n(-1.0), d3n(-3.0),
    alpha(0.10), beta(0.0), gamma(1.0), eta(0.0),
    energyU(1.0), gamma_min(0.01), residualStrength(0.20),
    kResP(1e-3), kResN(1e-3), bilinP(false), bilinN(false), valid(false)
{

    revertToStart();
}

QuickHys::QuickHys(int tag,
    double f1p, double d1p, double f2p, double d2p, double f3p, double d3p,
    double f1n, double d1n, double f2n, double d2n, double f3n, double d3n,
    double alpha, double beta, double gamma, double eta)
    : UniaxialMaterial(tag, 0),
    f1p(f1p), d1p(d1p), f2p(f2p), d2p(d2p), f3p(f3p), d3p(d3p),
    f1n(f1n), d1n(d1n), f2n(f2n), d2n(d2n), f3n(f3n), d3n(d3n),
    alpha(alpha), beta(beta), gamma(gamma), eta(eta),
    energyU(1.0), gamma_min(0.01), residualStrength(0.20),
    kResP(1e-3), kResN(1e-3), bilinP(false), bilinN(false), valid(false)
{
    setup();
    revertToStart();
}

// ------------------------------------------------------------
// Bilinear constructor
// ------------------------------------------------------------
QuickHys::QuickHys(int tag,
    double f1p, double d1p, double f2p, double d2p,
    double f1n, double d1n, double f2n, double d2n,
    double alpha, double beta, double gamma, double eta)
    : UniaxialMaterial(tag, 0),
    f1p(f1p), d1p(d1p), f2p(f2p), d2p(d2p), f3p(f2p), d3p(d2p),
    f1n(f1n), d1n(d1n), f2n(f2n), d2n(d2n), f3n(f2n), d3n(d2n),
    alpha(alpha), beta(beta), gamma(gamma), eta(eta),
    energyU(1.0), gamma_min(0.01), residualStrength(0.20),
    kResP(1e-3), kResN(1e-3), bilinP(false), bilinN(false), valid(false)
{
    setup();
    revertToStart();
}

QuickHys::~QuickHys() {}

// ------------------------------------------------------------
// setup(): derived quantities and input validation
// ------------------------------------------------------------
void QuickHys::setup()
{
    valid = false;

    // ---- optional third segment ---------------------------------------------
    bilinP = false;
    if (!(d3p > d2p)) {
        if (d3p < d2p - 1.0e-12) {
            opserr << "WARNING QuickHys tag " << this->getTag()
                << ": d3p <= d2p.  The third positive point is ignored and the "
                << "backbone is treated as bilinear (plateau at f2p).\n";
        }
        d3p = d2p;
        f3p = f2p;
        bilinP = true;
    }
    bilinN = false;
    if (!(d3n < d2n)) {
        if (d3n > d2n + 1.0e-12) {
            opserr << "WARNING QuickHys tag " << this->getTag()
                << ": d3n >= d2n.  The third negative point is ignored and the "
                << "backbone is treated as bilinear (plateau at f2n).\n";
        }
        d3n = d2n;
        f3n = f2n;
        bilinN = true;
    }

    // ---- geometry -----------------------------------------------------------
    bool ok = true;
    if (!(d1p > 0.0 && d2p > d1p)) {
        opserr << "ERROR QuickHys tag " << this->getTag()
            << ": positive displacements must satisfy 0 < d1p < d2p.\n";
        ok = false;
    }
    if (!(d1n < 0.0 && d2n < d1n)) {
        opserr << "ERROR QuickHys tag " << this->getTag()
            << ": negative displacements must satisfy 0 > d1n > d2n.\n";
        ok = false;
    }
    if (!(f1p > 0.0 && f2p > 0.0 && f3p > 0.0)) {
        opserr << "ERROR QuickHys tag " << this->getTag()
            << ": positive forces f1p, f2p, f3p must all be > 0.\n";
        ok = false;
    }
    if (!(f1n < 0.0 && f2n < 0.0 && f3n < 0.0)) {
        opserr << "ERROR QuickHys tag " << this->getTag()
            << ": negative forces f1n, f2n, f3n must all be < 0.\n";
        ok = false;
    }
    if (!ok) {
        energyU = 1.0;
        return;
    }

    if (alpha < 0.0) alpha = 0.0;
    if (alpha > 2.0) alpha = 2.0;
    if (beta < 0.0) beta = 0.0;
    if (eta < 0.0) eta = 0.0;

    if (!(gamma > 0.0)) gamma = 1.0;
    if (gamma > 1.0) gamma = 1.0;
    gamma_min = std::min(0.01, 0.5 * gamma);

    // ---- monotonic energy capacity --------------
    energyU = 0.5 * (
        d1p * f1p + (d2p - d1p) * (f1p + f2p) + (d3p - d2p) * (f2p + f3p)
        + d1n * f1n + (d2n - d1n) * (f1n + f2n) + (d3n - d2n) * (f2n + f3n));

    if (!(energyU > 0.0)) {
        opserr << "ERROR QuickHys tag " << this->getTag()
            << ": energy capacity is not positive.  Check the sign convention "
            << "(f1p..f3p > 0, f1n..f3n < 0, d1n..d3n < 0).\n";
        energyU = 1.0;
        return;
    }

    kResP = 1e-3 * (f1p / d1p);
    kResN = 1e-3 * (f1n / d1n);

    valid = true;
}

// ------------------------------------------------------------
// Damage index
// ------------------------------------------------------------
double QuickHys::damageIndex() const
{
    double De = (energyU > 0.0) ? Cenergy / energyU : 0.0;
    double D = beta * De;

    if (!(D > 0.0)) D = 0.0;
    if (D > 1.0) D = 1.0;
    return D;
}

// ------------------------------------------------------------
// Safe slope between two points (always returns a positive number)
// ------------------------------------------------------------
double QuickHys::safeSlope(double f1, double f2, double d1, double d2,
    double fallback)
{
    double dd = d1 - d2;
    if (std::fabs(dd) < 1.0e-12) return fallback;

    double e = (f1 - f2) / dd;
    if (!(e > 0.0) || !std::isfinite(e)) return fallback;
    return e;
}

// ============================================================
// Backbone
// ============================================================
double QuickHys::posBackForce(double d) const
{
    if (d <= 0.0) return 0.0;

    const double E1 = f1p / d1p;
    if (d <= d1p) return E1 * d;

    const double E2 = (f2p - f1p) / (d2p - d1p);
    if (d <= d2p) return f1p + E2 * (d - d1p);

    if (bilinP) return f2p + kResP * (d - d2p);        // plateau

    const double E3 = (f3p - f2p) / (d3p - d2p);
    if (d <= d3p) return f2p + E3 * (d - d2p);
    return f3p + kResP * (d - d3p);
}

double QuickHys::negBackForce(double d) const
{
    if (d >= 0.0) return 0.0;

    const double E1 = f1n / d1n;
    if (d >= d1n) return E1 * d;

    const double E2 = (f2n - f1n) / (d2n - d1n);
    if (d >= d2n) return f1n + E2 * (d - d1n);

    if (bilinN) return f2n + kResN * (d - d2n);        // plateau

    const double E3 = (f3n - f2n) / (d3n - d2n);
    if (d >= d3n) return f2n + E3 * (d - d2n);
    return f3n + kResN * (d - d3n);
}

double QuickHys::posBackTangent(double d) const
{
    if (d <= 0.0) return f1p / d1p;

    const double E1 = f1p / d1p;
    if (d <= d1p) return E1;

    const double E2 = (f2p - f1p) / (d2p - d1p);
    if (d <= d2p) return E2;

    if (bilinP) return kResP;                          // plateau

    const double E3 = (f3p - f2p) / (d3p - d2p);
    if (d <= d3p) return E3;
    return kResP;
}

double QuickHys::negBackTangent(double d) const
{
    if (d >= 0.0) return f1n / d1n;

    const double E1 = f1n / d1n;
    if (d >= d1n) return E1;

    const double E2 = (f2n - f1n) / (d2n - d1n);
    if (d >= d2n) return E2;

    if (bilinN) return kResN;                          // plateau

    const double E3 = (f3n - f2n) / (d3n - d2n);
    if (d >= d3n) return E3;
    return kResN;
}

// ============================================================
// setTrialStrain
// ============================================================
int QuickHys::setTrialStrain(double strain, double strainRate)
{
    (void)strainRate;

    // Rewind the trial state to the committed state
    Tdisp = Cdisp;
    Tfs = Cfs;
    Tks = Cks;
    TdMax = CdMax;
    TdMin = CdMin;
    TdNu = CdNu;
    TdPu = CdPu;
    Tenergy = Cenergy;
    TloadIndicator = CloadIndicator;

    if (!valid) {
        opserr << "ERROR QuickHys tag " << this->getTag()
            << ": material is not initialised (invalid parameters).\n";
        return -1;
    }

    Tdisp = strain;
    const double dDisp = Tdisp - Cdisp;

    // Re-evaluating the committed point
    if (dDisp == 0.0) return 0;

    // ---- damage for this step ------------------
    double D = Cdmg;
    double sdeg = 1.0 - (1.0 - residualStrength) * D;   // strength multiplier

    // ---- branch boundaries --------------------------------------------------
    double xP = (CdMax > 0.0) ? CdMax : d1p;
    double xN = (CdMin < 0.0) ? CdMin : d1n;

    // ---- envelope -----------------------------------------------------------
    Tenv = 0;
    if (CdMax == 0.0 && CdMin == 0.0) {
        if (Tdisp >= 0.0) {
            Tfs = sdeg * posBackForce(Tdisp);
            Tks = sdeg * posBackTangent(Tdisp);
            TdMax = Tdisp;
            TloadIndicator = 1;
            Tenv = 1;
        }
        else {
            Tfs = sdeg * negBackForce(Tdisp);
            Tks = sdeg * negBackTangent(Tdisp);
            TdMin = Tdisp;
            TloadIndicator = 2;
            Tenv = -1;
        }
    }
    else if (Tdisp >= xP) {
        Tfs = sdeg * posBackForce(Tdisp);
        Tks = sdeg * posBackTangent(Tdisp);
        TdMax = Tdisp;
        TloadIndicator = 1;
        Tenv = 1;
    }
    else if (Tdisp <= xN) {
        Tfs = sdeg * negBackForce(Tdisp);
        Tks = sdeg * negBackTangent(Tdisp);
        TdMin = Tdisp;
        TloadIndicator = 2;
        Tenv = -1;
    }
    // ---- interior -----------------------------------------------------------
    else if (dDisp > 0.0) {
        posInterior(Tdisp, D, sdeg, xP, xN, Tfs, Tks, TdNu, TloadIndicator);
        TdMax = CdMax;
        TdMin = CdMin;
    }
    else {
        negInterior(Tdisp, D, sdeg, xP, xN, Tfs, Tks, TdPu, TloadIndicator);
        TdMax = CdMax;
        TdMin = CdMin;
    }

    Tenergy = Cenergy + 0.5 * (Cfs + Tfs) * dDisp;
    return 0;
}

// ============================================================
// posInterior
// ============================================================
void QuickHys::posInterior(double s, double D, double sdeg, double xP, double xN,
    double& f, double& k, double& dNu, int& ind)
{
    (void)xN;                            
    const double E1p_ = f1p / d1p;

    double Eup = safeSlope(negBackForce(CdMin), alpha * f1p, CdMin, alpha * d1p, E1p_);
    if (!(Eup > 0.0)) Eup = E1p_;

    double xA, yA;                      
    if (Cfs < 0.0) {
        dNu = Cdisp - Cfs / Eup;         
        if (s <= dNu) {                  
            k = Eup;
            f = Cfs + Eup * (s - Cdisp);
            ind = 1;
            return;
        }
        xA = dNu;
        yA = 0.0;
    }
    else if (CminorLeg || CloadDir < 0) {
        double yPc = sdeg * posBackForce(xP);
        double e = (xP > Cdisp) ? (yPc - Cfs) / (xP - Cdisp) : Eup;
        if (!(e > 0.0)) e = Eup;
        k = e;
        f = Cfs + e * (s - Cdisp);
        ind = 1;
        return;
    }
    else {
        xA = dNu;
        yA = 0.0;
    }

    double yP = sdeg * posBackForce(xP);
    // unloading stiffness
    double Eun = safeSlope(yP, alpha * f1n, xP, alpha * d1n, E1p_);
    if (!(Eun > 0.0)) Eun = E1p_;

    double g = gamma * (1.0 - eta * D);
    if (g < gamma_min) g = gamma_min;
    if (g > 1.0) g = 1.0;

    if (!(xP > xA)) {                  
        k = Eup;
        f = Cfs + Eup * (s - Cdisp);
        ind = 1;
        return;
    }

    // ---- reloading path -------------------

    double x0 = xP - yP / Eun;
    double xT = xP - (1.0 - g) * yP / Eun;
    double yT = g * yP;

    if (x0 <= xA) {                      // kink at or behind the anchor
        double e = (yP - yA) / (xP - xA);
        if (!(e > 0.0)) e = Eup;
        k = e;
        f = yA + e * (s - xA);
    }
    else {
        double Epinch1 = (xT > xA) ? yT / (xT - xA) : Eun;
        if (!(Epinch1 > 0.0)) Epinch1 = Eun;
        double pinchingY = Epinch1 * (x0 - xA);

        if (s <= x0) {                   // first reload segment
            double e1 = (pinchingY - yA) / (x0 - xA);   // = Epinch1 if yA == 0
            if (!(e1 > 0.0)) e1 = Epinch1;
            k = e1;
            f = yA + e1 * (s - xA);
        }
        else {                           // second reload segment
            double e2 = (pinchingY - yP) / (x0 - xP);
            if (!(e2 > 0.0)) e2 = Eun;
            k = e2;
            f = pinchingY + e2 * (s - x0);
        }
    }

    ind = 1;
}

// ============================================================
// negInterior
// ============================================================
void QuickHys::negInterior(double s, double D, double sdeg, double xP, double xN,
    double& f, double& k, double& dPu, int& ind)
{
    (void)xP;                         
    // in posInterior
    const double E1n_ = f1n / d1n;

    double Eun = safeSlope(posBackForce(CdMax), alpha * f1n, CdMax, alpha * d1n, E1n_);
    if (!(Eun > 0.0)) Eun = E1n_;

    double xA, yA;
    if (Cfs > 0.0) {
        dPu = Cdisp - Cfs / Eun;         
        if (s >= dPu) {                  
            k = Eun;
            f = Cfs + Eun * (s - Cdisp);
            ind = 2;
            return;
        }
        xA = dPu;
        yA = 0.0;
    }
    else if (CminorLeg || CloadDir > 0) {

        double yNc = sdeg * negBackForce(xN);
        double e = (xN < Cdisp) ? (yNc - Cfs) / (xN - Cdisp) : Eun;
        if (!(e > 0.0)) e = Eun;
        k = e;
        f = Cfs + e * (s - Cdisp);
        ind = 2;
        return;
    }
    else {
        xA = dPu;
        yA = 0.0;
    }

    double yN = sdeg * negBackForce(xN);   // negative
    // unloading stiffness
    double Eup = safeSlope(yN, alpha * f1p, xN, alpha * d1p, E1n_);
    if (!(Eup > 0.0)) Eup = E1n_;

    double g = gamma * (1.0 - eta * D);
    if (g < gamma_min) g = gamma_min;
    if (g > 1.0) g = 1.0;

    if (!(xN < xA)) {
        k = Eup;
        f = Cfs + Eup * (s - Cdisp);
        ind = 2;
        return;
    }

    // ---- reloading path -----
    double x0 = xN + (-yN) / Eup;
    double xT = xN + (1.0 - g) * (-yN) / Eup;
    double yT = g * yN;

    if (x0 >= xA) {                      // kink at or behind the anchor
        double e = (yN - yA) / (xN - xA);
        if (!(e > 0.0)) e = Eup;
        k = e;
        f = yA + e * (s - xA);
    }
    else {
        double Epinch1 = (xT < xA) ? yT / (xT - xA) : Eup;
        if (!(Epinch1 > 0.0)) Epinch1 = Eup;
        double pinchingY = Epinch1 * (x0 - xA);

        if (s >= x0) {                   // first reload segment
            double e1 = (pinchingY - yA) / (x0 - xA);   // = Epinch1 if yA == 0
            if (!(e1 > 0.0)) e1 = Epinch1;
            k = e1;
            f = yA + e1 * (s - xA);
        }
        else {                           // second reload segment
            double e2 = (pinchingY - yN) / (x0 - xN);
            if (!(e2 > 0.0)) e2 = Eup;
            k = e2;
            f = pinchingY + e2 * (s - x0);
        }
    }

    ind = 2;
}

// ============================================================
// State management
// ============================================================
int QuickHys::commitState()
{
    int newDir = (Tdisp > Cdisp) ? 1 : ((Tdisp < Cdisp) ? -1 : CloadDir);

    Cdisp = Tdisp;
    Cfs = Tfs;
    Cks = Tks;

    if (Tenv == 1)  CdMax = std::max(CdMax, Tdisp);
    if (Tenv == -1) CdMin = std::min(CdMin, Tdisp);

    Cenergy = std::max(Cenergy, Tenergy);
    Tenergy = Cenergy;

    bool reversal = (newDir != 0 && CloadDir != 0 && newDir != CloadDir);
    if (reversal) {
        CdmgPending = true;
        CminorLeg = (newDir > 0) ? (Cfs > 0.0) : (Cfs < 0.0);
    }
    CloadDir = newDir;

    if (CdmgPending && Tenv == 0) {
        Cdmg = damageIndex();
        CdmgPending = false;
    }

    CdNu = TdNu;
    CdPu = TdPu;
    CloadIndicator = TloadIndicator;

    return 0;
}

int QuickHys::revertToLastCommit()
{
    Tdisp = Cdisp;
    Tfs = Cfs;
    Tks = Cks;
    TdMax = CdMax;
    TdMin = CdMin;
    TdNu = CdNu;
    TdPu = CdPu;
    Tenergy = Cenergy;
    TloadIndicator = CloadIndicator;
    return 0;
}

int QuickHys::revertToStart()
{
    Cdisp = 0.0;
    Cfs = 0.0;
    Cks = (valid && d1p != 0.0) ? (f1p / d1p) : 1.0;

    CdMax = 0.0;
    CdMin = 0.0;
    Cenergy = 0.0;
    Cdmg = 0.0;
    CdmgPending = false;
    CminorLeg = false;
    CdPu = 0.0;
    CdNu = 0.0;
    CloadIndicator = 0;
    CloadDir = 0;

    Tdisp = Cdisp;
    Tfs = Cfs;
    Tks = Cks;
    TdMax = CdMax;
    TdMin = CdMin;
    Tenergy = Cenergy;
    TdNu = CdNu;
    TdPu = CdPu;
    TloadIndicator = 0;

    return 0;
}

// ============================================================
// Accessors
// ============================================================
double QuickHys::getStress() { return Tfs; }
double QuickHys::getTangent() { return Tks; }
double QuickHys::getStrain() { return Tdisp; }

double QuickHys::getInitialTangent()
{
    return (d1p != 0.0) ? (f1p / d1p) : 0.0;
}

UniaxialMaterial* QuickHys::getCopy()
{
    QuickHys* theCopy = new QuickHys(this->getTag(),
        f1p, d1p, f2p, d2p, f3p, d3p,
        f1n, d1n, f2n, d2n, f3n, d3n,
        alpha, beta, gamma, eta);

    // committed state only; revertToLastCommit() synchronises the trial state
    theCopy->Cdisp = Cdisp;
    theCopy->Cfs = Cfs;
    theCopy->Cks = Cks;
    theCopy->CdMax = CdMax;
    theCopy->CdMin = CdMin;
    theCopy->Cenergy = Cenergy;
    theCopy->Cdmg = Cdmg;
    theCopy->CdmgPending = CdmgPending;
    theCopy->CminorLeg = CminorLeg;
    theCopy->CdPu = CdPu;
    theCopy->CdNu = CdNu;
    theCopy->CloadIndicator = CloadIndicator;
    theCopy->CloadDir = CloadDir;

    theCopy->revertToLastCommit();
    return theCopy;
}

void QuickHys::Print(OPS_Stream& s, int flag)
{
    s << "QuickHys: tag=" << this->getTag() << "\n";
    if (flag == 0) return;

    s << "  backbone: " << (bilinP ? "bilinear" : "trilinear") << " (+) / "
        << (bilinN ? "bilinear" : "trilinear") << " (-)\n";
    s << "  backbone +: " << d1p << "/" << f1p << "  "
        << d2p << "/" << f2p;
    if (!bilinP) s << "  " << d3p << "/" << f3p;
    s << "\n";
    s << "  backbone -: " << d1n << "/" << f1n << "  "
        << d2n << "/" << f2n;
    if (!bilinN) s << "  " << d3n << "/" << f3n;
    s << "\n";
    s << "  alpha=" << alpha << " beta=" << beta
        << " gamma=" << gamma << " eta=" << eta << "\n";
    s << "  state: disp=" << Cdisp << " force=" << Cfs
        << " K=" << Cks << " dMax=" << CdMax << " dMin=" << CdMin
        << " energy=" << Cenergy << " damage="
        << damageIndex() << "\n";
}

// ============================================================
// Serialization 
// ============================================================
int QuickHys::sendSelf(int commitTag, Channel& theChannel)
{
    Vector data(28);
    data(0) = this->getTag();
    data(1) = f1p;   data(2) = d1p;   data(3) = f2p;   data(4) = d2p;
    data(5) = f3p;   data(6) = d3p;   data(7) = f1n;   data(8) = d1n;
    data(9) = f2n;   data(10) = d2n;  data(11) = f3n;  data(12) = d3n;
    data(13) = alpha; data(14) = beta; data(15) = gamma; data(16) = eta;
    data(17) = Cdisp; data(18) = Cfs;  data(19) = Cks;
    data(20) = CdMax; data(21) = CdMin; data(22) = Cenergy;
    data(23) = CdPu;  data(24) = CdNu;
    data(25) = static_cast<double>(CloadIndicator);
    data(26) = gamma_min;
    data(27) = energyU;

    if (theChannel.sendVector(this->getDbTag(), commitTag, data) < 0) {
        opserr << "QuickHys::sendSelf - failed to send data.\n";
        return -1;
    }
    return 0;
}

int QuickHys::recvSelf(int commitTag, Channel& theChannel,
    FEM_ObjectBroker& theBroker)
{
    (void)theBroker;

    Vector data(28);
    if (theChannel.recvVector(this->getDbTag(), commitTag, data) < 0) {
        opserr << "QuickHys::recvSelf - failed to receive data.\n";
        return -1;
    }

    this->setTag(static_cast<int>(data(0)));
    f1p = data(1);   d1p = data(2);   f2p = data(3);   d2p = data(4);
    f3p = data(5);   d3p = data(6);   f1n = data(7);   d1n = data(8);
    f2n = data(9);   d2n = data(10);  f3n = data(11);  d3n = data(12);
    alpha = data(13); beta = data(14); gamma = data(15); eta = data(16);

    // recompute the derived quantities from the parameters
    setup();
    if (!valid) return -1;

    Cdisp = data(17); Cfs = data(18); Cks = data(19);
    CdMax = data(20); CdMin = data(21); Cenergy = data(22);
    CdPu = data(23);  CdNu = data(24);
    CloadIndicator = static_cast<int>(data(25));

    // recompute the damage index from the committed state
    Cdmg = damageIndex();
    CloadDir = 0;
    CminorLeg = false;

    revertToLastCommit();
    return 0;
}
