#ifndef MLP_DISCRIMINANT_H
#define MLP_DISCRIMINANT_H

class H4LTools;

// JHUGenMELA is installed after the CMSSW build.
class MLPDiscriminant {
public:
    virtual ~MLPDiscriminant() = default;
    virtual float discriminant(const H4LTools& worker, float mass, bool sr) = 0;
    virtual void reset() = 0;
};

#endif
