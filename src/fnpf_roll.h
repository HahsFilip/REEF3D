// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

// Optional per-body input for the native FNPF rigid-body integrator.
class fnpf_roll
{
    std::vector<double> time_, moment_;
    std::ofstream out_;
public:
    bool enabled = false;
    int axis = 0; // 1 for a ship aligned with y in a piston tank
    double b1 = 0, b2 = 0;
    void read(int body, double rho, bool writer, bool restart);
    double torque(double t) const;
    double damping(double rate) const { return -(b1+b2*std::abs(rate))*rate; }
    void record(double t, double rate, double applied, double loss);
    static double stage(int scheme, int i)
    {
        if(i==0) return 0;
        if(scheme==3) return i==1 ? 1 : 0.5;
        if(scheme==5) return 1;
        return i==3 ? 1 : 0.5;
    }
};
