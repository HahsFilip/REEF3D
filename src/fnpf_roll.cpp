// SPDX-License-Identifier: GPL-3.0-or-later
#include "fnpf_roll.h"
#include "coral/hydro/coral_roll_damping.h"
#include <algorithm>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
// Whitespace separated text with optional comments. Reject trailing fields.
template<class F> void rows(const std::string &path, F parse)
{
    std::ifstream in(path);
    if(!in) throw std::runtime_error("Cannot open "+path);
    int line=0;
    for(std::string s; std::getline(in,s); )
    {
        ++line;
        std::istringstream row(s.substr(0,s.find('#')));
        row >> std::ws;
        if(row.eof()) continue;
        std::string extra;
        if(!parse(row) || (row >> extra))
            throw std::runtime_error("Invalid roll input "+path+" line "+std::to_string(line));
    }
    if(in.bad()) throw std::runtime_error("Read error "+path);
}
}

void fnpf_roll::read(int body, double rho, bool writer, bool restart)
{
    const std::string base="fnpf_roll_"+std::to_string(body);
    if(!std::filesystem::exists(base+".in")) return;
    coral::ikeda_hull hull;
    double amplitude=0, omega=0;
    std::string file;
    rows(base+".in",[&](std::istream &r)->bool {
        std::string tag;
        r >> tag;
        if(tag=="axis") { std::string a; r >> a; axis=(a=="y"); return a=="x" || a=="y"; }
        if(tag=="torque" && file.empty()) return bool(r >> file);
        if(tag=="ikeda" && amplitude==0)
            return (r >> amplitude >> omega >> hull.nu >> hull.L >> hull.B >> hull.d
                      >> hull.Cb >> hull.Cm >> hull.OG) && amplitude>0 && omega>0 &&
                   hull.nu>0 && hull.L>0 && hull.B>0 && hull.d>0 &&
                   hull.Cb>0 && hull.Cb<=1 && hull.Cm>0 && hull.Cm<=1;
        if(tag!="section" || !amplitude) return false;
        coral::ikeda_section s;
        if(!(r >> s.x >> s.B >> s.d >> s.sigma >> s.R) || s.B<=0 || s.d<=0 ||
           s.sigma<=0 || s.sigma>1 || s.R<0 || (!hull.sec.empty() && s.x<=hull.sec.back().x))
            return false;
        hull.sec.push_back(s);
        return true;
    });
    if(amplitude)
    {
        if(hull.sec.size()<2 || rho<=0) throw std::runtime_error(base+": need sections and density");
        coral::ikeda_fit(hull,rho,amplitude,omega,0.0,b1,b2);
        if(!std::isfinite(b1+b2) || b1<0 || b2<0)
            throw std::runtime_error(base+": invalid Ikeda coefficients");
    }
    if(!file.empty())
    {
        rows(file,[&](std::istream &r)->bool {
            double t,m;
            if(!(r >> t >> m) || !std::isfinite(t) || !std::isfinite(m) ||
               (!time_.empty() && t<=time_.back())) return false;
            time_.push_back(t);
            moment_.push_back(m);
            return true;
        });
        if(time_.size()<2) throw std::runtime_error(file+": need two or more samples");
    }
    if(!amplitude && file.empty()) throw std::runtime_error(base+": empty configuration");
    enabled=true;
    if(writer)
    {
        std::cout << base << " B1=" << b1 << " B2=" << b2 << " torque samples=" << time_.size() << std::endl;
        out_.open(base+".dat",restart ? std::ios::app : std::ios::trunc);
        if(!out_) throw std::runtime_error("Cannot write "+base+".dat");
        out_ << std::setprecision(16) << "# t_s rate_rad_s applied_Nm damping_Nm B1 B2\n";
    }
}

double fnpf_roll::torque(double t) const
{
    if(time_.empty() || t<time_.front() || t>time_.back()) return 0;
    const auto i=std::lower_bound(time_.begin(),time_.end(),t)-time_.begin();
    if(i==0 || time_[i]==t) return moment_[i];
    return std::lerp(moment_[i-1],moment_[i],(t-time_[i-1])/(time_[i]-time_[i-1]));
}

void fnpf_roll::record(double t, double rate, double applied, double loss)
{
    if(out_.is_open())
        out_ << t << ' ' << rate << ' ' << applied << ' ' << loss << ' ' << b1 << ' ' << b2 << std::endl;
}
