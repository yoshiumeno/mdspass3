#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>
#include <array>
#include <cstring>
#include <FL/fl_ask.H>
#include "myheader.h"

void potential();
void bookkeep();
void bookkeep_alloc(int size);
void bond_set();
void pot_initialize_all();
void inverse(double mat[][3], double imat[][3]);
void rigid_shift_cfg(float z, float dx, float dy, float dz);

namespace {
using Positions = std::vector<std::array<double, 3>>;

Positions positions()
{
    Positions p(atom.natom + 1);
    for (int i = 1; i <= atom.natom; ++i)
        p[i] = {atom.rx[i], atom.ry[i], atom.rz[i]};
    return p;
}

void set_positions(const Positions& p)
{
    for (int i = 1; i <= atom.natom; ++i) {
        atom.rx[i] = p[i][0]; atom.ry[i] = p[i][1]; atom.rz[i] = p[i][2];
    }
}

void refresh_display()
{
    cell.Setlen();
    cellx = cell.len[0]/ang; celly = cell.len[1]/ang; cellz = cell.len[2]/ang;
    cell1x=cell.hmat[0][0]/ang; cell1y=cell.hmat[1][0]/ang; cell1z=cell.hmat[2][0]/ang;
    cell2x=cell.hmat[0][1]/ang; cell2y=cell.hmat[1][1]/ang; cell2z=cell.hmat[2][1]/ang;
    cell3x=cell.hmat[0][2]/ang; cell3y=cell.hmat[1][2]/ang; cell3z=cell.hmat[2][2]/ang;
    f_max = atom.Fmax()/eV*ang;
    epotatom = atom.epotsum/eV/atom.natom;
}

bool stopped_model()
{
    if (mdmotion != 0 || atom.natom <= 0 || atom.QC) {
        fl_alert("Stop MD and load an atomistic model first (QC not supported).");
        return false;
    }
    return true;
}

bool valid_cut(float z)
{
    return std::isfinite(z) && z > 0 && z < 1;
}

bool valid_cell()
{
    const double volume = cell.Getvolume();
    return std::isfinite(volume) && volume > 1.e-33;
}

// GSF v1 supports the metallic potentials used in the exercises.
// Their force routines consume book.alist with explicit periodic image indices.
bool supported_scan_potential()
{
    if (book.algo != 1) return false;
    if (strcmp(atom.potential_func, "Morse") == 0) return true;
    if (strcmp(atom.potential_func, "EAM") != 0) return false;
    if (strcmp(atom.potential_arg, "GEAM") == 0) return true;
    if (strcmp(atom.potential_arg, "Mishin") != 0) return false;
    const char* species=atom.asp[1];
    if (strcmp(species,"Al") && strcmp(species,"Cu") &&
        strcmp(species,"Ni") && strcmp(species,"Au")) return false;
    for (int i=2; i<=atom.natom; ++i)
        if (strcmp(species, atom.asp[i]) != 0) return false;
    return true;
}

// Exact periodic-image enumeration for the GSF path. If |r| < R,
// each component of H^-1 r is bounded by R times the corresponding
// reciprocal-row norm. Enumerate these integer ranges, then test |r|.
// This also works with unwrapped atoms and a sheared third cell vector.
// Do not use the approximate closest-image shortcut of ordinary bookkeep().
bool exact_bookkeep(double radius)
{
    if (!valid_cell() || !std::isfinite(radius) || radius <= 0) return false;
    cell.Setlen();
    inverse(cell.hmat, cell.hinmat);
    atom.Calcq();
    double bound[3];
    const int periodic[3] = {cell.pbcx, cell.pbcy, cell.pbcz};
    for (int k=0; k<3; ++k) {
        const double* h = cell.hinmat[k];
        bound[k] = radius * std::sqrt(h[0]*h[0]+h[1]*h[1]+h[2]*h[2]);
        // Refuse pathological cells rather than attempting huge image loops.
        if (!std::isfinite(bound[k]) || bound[k] > 20) return false;
    }
    book.frc = radius; book.frc2 = radius*radius; frc_f = radius/ang;
    if (book.alloc || !book.alist || book.natom != atom.natom)
        bookkeep_alloc(std::max(book.nbook_new, 100));
    using Entry = std::array<int,4>;
    std::vector<std::vector<Entry>> lists(atom.natom+1);
    size_t maxn=0;
    for (int i=1; i<=atom.natom; ++i) {
        for (int j=1; j<=atom.natom; ++j) {
            const double dq[3] = {atom.qx[j]-atom.qx[i], atom.qy[j]-atom.qy[i],
                                  atom.qz[j]-atom.qz[i]};
            int lo[3], hi[3];
            for (int k=0; k<3; ++k) {
                if (!std::isfinite(dq[k]) || std::abs(dq[k])>1.e6) return false;
                lo[k] = periodic[k] ? static_cast<int>(std::ceil(-dq[k]-bound[k]-1.e-10)) : 0;
                hi[k] = periodic[k] ? static_cast<int>(std::floor(-dq[k]+bound[k]+1.e-10)) : 0;
            }
            for (int x=lo[0]; x<=hi[0]; ++x)
                for (int y=lo[1]; y<=hi[1]; ++y)
                    for (int z=lo[2]; z<=hi[2]; ++z) {
                        if (i==j && x==0 && y==0 && z==0) continue;
                        const double d2 = atom.Dist2(i,j,x,y,z);
                        if (!std::isfinite(d2) || d2<1.e-30) return false;
                        if (d2 < book.frc2) lists[i].push_back({j,x,y,z});
                    }
        }
        maxn = std::max(maxn,lists[i].size());
    }
    if (maxn >= static_cast<size_t>(book.nbook))
        bookkeep_alloc(static_cast<int>(maxn+maxn/2+1));
    for (int i=1; i<=atom.natom; ++i) {
        book.alistnum[i] = static_cast<int>(lists[i].size());
        for (size_t j=0; j<lists[i].size(); ++j)
            for (int k=0; k<4; ++k) book.alist[i][j+1][k]=lists[i][j][k];
    }
    return true;
}

bool evaluate(bool exact)
{
    if (exact) {
        // Start conservatively: potential() can update rcut on initialization.
        // Repeat with an exact list if that update enlarged the search radius.
        for (int pass=0; pass<3; ++pass) {
            const double radius = std::max(10.0*ang,
                std::max(book.frc, (static_cast<double>(rcut_f)+frcmar+0.01)*ang));
            if (!exact_bookkeep(radius)) return false;
            potential();
            if (rcut_f*ang <= radius && book.frc <= radius*(1+1.e-8)) break;
            if (pass==2) return false;
        }
    } else {
        bookkeep();
        potential();
    }
    if (!std::isfinite(atom.epotsum)) return false;
    for (int i=1; i<=atom.natom; ++i)
        if (!std::isfinite(atom.fx[i]) || !std::isfinite(atom.fy[i]) ||
            !std::isfinite(atom.fz[i])) return false;
    return true;
}

struct RelaxResult {
    int iterations=0;
    double max_force=std::numeric_limits<double>::quiet_NaN();
    bool valid=false, converged=false;
};

double max_normal_force(const std::vector<unsigned char>& mobile)
{
    double f=0;
    for (int i=1; i<=atom.natom; ++i)
        if (mobile[i]) f=std::max(f,std::abs(atom.fz[i]*ang/eV));
    return f;
}

// Fixed cell, fixed x and y. Backtracking projected steepest descent,
// in eV and Angstrom units; no call to md(), no thermostat or loading.
// Each accepted step lowers the potential energy (Armijo condition).
RelaxResult relax_normal(const std::vector<unsigned char>& mobile,
                         int maxstep, double tolerance, bool exact)
{
    RelaxResult result;
    if (!evaluate(exact)) return result;
    result.valid=true;
    double step=0.05; // Angstrom^2/eV
    std::vector<double> z0(atom.natom+1), f(atom.natom+1);
    for (;;) {
        result.max_force=max_normal_force(mobile);
        if (result.max_force <= tolerance) { result.converged=true; return result; }
        if (result.iterations >= maxstep) return result;
        const double energy0=atom.epotsum/eV;
        double f2=0;
        for (int i=1; i<=atom.natom; ++i) {
            z0[i]=atom.rz[i];
            f[i]=mobile[i] ? atom.fz[i]*ang/eV : 0;
            f2+=f[i]*f[i];
        }
        double trial=std::min(step,0.05/result.max_force); // cap displacement at 0.05 A
        bool accepted=false;
        for (int retry=0; retry<24; ++retry) {
            for (int i=1; i<=atom.natom; ++i) atom.rz[i]=z0[i]+trial*f[i]*ang;
            if (evaluate(exact) && atom.epotsum/eV <= energy0-1.e-4*trial*f2) {
                accepted=true;
                break;
            }
            trial*=0.5;
        }
        if (!accepted) {
            for (int i=1; i<=atom.natom; ++i) atom.rz[i]=z0[i];
            result.valid=evaluate(exact);
            return result;
        }
        ++result.iterations;
        step=std::min(0.5,trial*1.5);
    }
}

std::vector<unsigned char> upper_half(float z)
{
    inverse(cell.hmat,cell.hinmat);
    atom.Calcq();
    std::vector<unsigned char> upper(atom.natom+1);
    for (int i=1; i<=atom.natom; ++i)
        upper[i] = atom.qz[i] > z;
    return upper;
}

void translate_upper(const std::vector<unsigned char>& upper,
                     double dx,double dy,double dz)
{
    cell.hmat[0][2]+=dx*ang; cell.hmat[1][2]+=dy*ang; cell.hmat[2][2]+=dz*ang;
    inverse(cell.hmat,cell.hinmat);
    for (int i=1; i<=atom.natom; ++i) if (upper[i]) {
        atom.rx[i]+=dx*ang; atom.ry[i]+=dy*ang; atom.rz[i]+=dz*ang;
    }
}
} // namespace

void rigid_shift_xy(float z, float dx, float dy, float dz, int ix, int iy)
{
    if (!stopped_model()) return;
    if (!valid_cut(z) || !valid_cell() || !std::isfinite(dx) || !std::isfinite(dy) ||
        dz!=0 || ix<0 || iy<0 || (ix==0 && iy==0) ||
        (ix>0 && dx==0) || (iy>0 && dy==0) ||
        (static_cast<double>(ix)+1)*(static_cast<double>(iy)+1)>10001 ||
        (gsf_relax_normal && (rigid_shift_relax_maxstep<1 ||
         !std::isfinite(gsf_force_tolerance) || gsf_force_tolerance<=0))) {
        fl_alert("Invalid GSF settings. dz must be 0; Nx/Ny are intervals (0 for an unused axis). Max 10001 points.");
        return;
    }
    if (!cell.pbcx || !cell.pbcy || !cell.pbcz) {
        fl_alert("GSF scan requires periodic boundaries in all three directions.");
        return;
    }
    cell.Setlen();
    if (std::abs(cell.hmat[2][0])>1.e-6*cell.len[0] ||
        std::abs(cell.hmat[2][1])>1.e-6*cell.len[1] || cell.hmat[2][2]<=0) {
        fl_alert("Rotate the model so the slip plane (cell vectors 1 and 2) is parallel to xy.");
        return;
    }
    if (!supported_scan_potential()) {
        fl_alert("GSF scan currently supports Morse, GEAM and single-species Mishin EAM (bookkeeping mode 1).");
        return;
    }
    const double ax=cell.hmat[1][0]*cell.hmat[2][1]-cell.hmat[2][0]*cell.hmat[1][1];
    const double ay=cell.hmat[2][0]*cell.hmat[0][1]-cell.hmat[0][0]*cell.hmat[2][1];
    const double az=cell.hmat[0][0]*cell.hmat[1][1]-cell.hmat[1][0]*cell.hmat[0][1];
    const double area=std::sqrt(ax*ax+ay*ay+az*az)/(ang*ang);
    if (!std::isfinite(area) || area<=0) { fl_alert("Invalid slip-plane area."); return; }

    // Require a model represented within one cell along the normal.
    // Otherwise the fractional cut could introduce extra fault planes.
    const auto upper=upper_half(z);
    int nupper=0;
    for (int i=1; i<=atom.natom; ++i) {
        if (!std::isfinite(atom.qz[i]) || atom.qz[i]<-1.e-7 || atom.qz[i]>1+1.e-7 ||
            std::abs(atom.qz[i]-z)<1.e-7) {
            fl_alert("Wrap atoms into the cell and place the cut between atomic layers.");
            return;
        }
        nupper+=upper[i];
    }
    if (nupper==0 || nupper==atom.natom) {
        fl_alert("The cut must separate the model into two nonempty groups.");
        return;
    }

    const Positions initial=positions();
    double h0[3][3]; std::memcpy(h0,cell.hmat,sizeof(h0));
    const std::vector<unsigned char> all(atom.natom+1,1);
    // Keep the unshifted initial configuration as the common start for each point.
    auto restore=[&]() {
        set_positions(initial);
        std::memcpy(cell.hmat,h0,sizeof(h0));
        inverse(cell.hmat,cell.hinmat);
    };

    FILE* csv=std::fopen("gsf.csv","w");
    if (!csv) { fl_alert("Cannot write gsf.csv in the working directory."); return; }
    FILE* legacy=std::fopen("gsf.d","w");
    if (!legacy) {
        std::fclose(csv); fl_alert("Cannot write gsf.d in the working directory."); return;
    }
    std::fprintf(csv,"ux_A,uy_A,energy_eV,gamma_mJ_m2,max_force_eV_A,iterations,converged,area_A2,mode,status\n");
    double e0=0;
    int failed=0, written=0;
    bool aborted=false;
    pot_initialize_all();
    for (int j=0; j<=iy && !aborted; ++j) {
        for (int i=0; i<=ix; ++i) {
            restore();
            const double ux=static_cast<double>(i)*dx, uy=static_cast<double>(j)*dy;
            translate_upper(upper,ux,uy,0);
            RelaxResult r;
            if (gsf_relax_normal)
                r=relax_normal(all,rigid_shift_relax_maxstep,gsf_force_tolerance,true);
            else {
                r.valid=evaluate(true);
                if (r.valid) r.max_force=max_normal_force(all);
            }
            const double energy=r.valid ? atom.epotsum/eV : std::numeric_limits<double>::quiet_NaN();
            if (i==0 && j==0) e0=energy;
            const bool ok=r.valid && (!gsf_relax_normal || r.converged);
            if (!ok) ++failed;
            if (!r.valid || (i==0 && j==0 && !ok)) aborted=true;
            const double gamma=(!aborted && r.valid) ? (energy-e0)/area*(eV/(ang*ang))*1000 :
                std::numeric_limits<double>::quiet_NaN();
            std::fprintf(csv,"%.10g,%.10g,%.15g,%.12g,%.10g,%d,%s,%.12g,%s,%s\n",
                ux,uy,energy,gamma,r.max_force,r.iterations,
                gsf_relax_normal ? (r.converged ? "1":"0") : "NA",area,
                gsf_relax_normal ? "relaxed":"rigid",
                !r.valid ? "invalid" : (!ok ? "not_converged":"ok"));
            // Keep the old 3-column eV/atom format; now relative shifts and origin included.
            std::fprintf(legacy,"%.10g %.10g %.15g\n",ux,uy,energy/atom.natom);
            ++written;
            std::printf("GSF %d/%d, %d/%d: gamma=%.6g mJ/m2, Fzmax=%.6g eV/A, %d steps%s\n",
                i,ix,j,iy,gamma,r.max_force,r.iterations,ok?"":" (not converged/invalid)");
            if (std::fflush(csv)!=0 || std::fflush(legacy)!=0) aborted=true;
            if (aborted) break;
        }
        std::fprintf(legacy,"\n");
    }
    if (std::fclose(csv)!=0) aborted=true;
    if (std::fclose(legacy)!=0) aborted=true;
    restore();
    const bool restored=evaluate(true);
    if (restored) { bond_set(); refresh_display(); }
    if (aborted || !restored)
        fl_alert("GSF scan stopped after %d points. Check gsf.csv and console; do not use incomplete data.",written);
    else if (failed)
        fl_alert("GSF scan completed: %d points, %d not converged. Check gsf.csv before using results.",written,failed);
    else
        fl_message("GSF scan completed: %d points. Results: gsf.csv and gsf.d (original model restored).",written);
}

void rigid_shift_cfg(float z, float dx, float dy, float dz)
{
    // Determine group membership BEFORE changing the cell (especially for dz).
    const auto upper=upper_half(z);
    translate_upper(upper,dx,dy,dz);
}

void rigid_shift(float z, float dx, float dy, float dz)
{
    if (!stopped_model() || !valid_cell()) return;
    if (!valid_cut(z) || !std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(dz)) {
        fl_alert("Invalid rigid shift settings."); return;
    }
    double determinant=cell.Getvolume();
    determinant+=ang*(dx*(cell.hmat[1][0]*cell.hmat[2][1]-cell.hmat[2][0]*cell.hmat[1][1])
                     +dy*(cell.hmat[2][0]*cell.hmat[0][1]-cell.hmat[0][0]*cell.hmat[2][1])
                     +dz*(cell.hmat[0][0]*cell.hmat[1][1]-cell.hmat[1][0]*cell.hmat[0][1]));
    if (!std::isfinite(determinant) || determinant<=1.e-33) {
        fl_alert("Shift would invert or collapse the cell."); return;
    }
    const auto initial=positions();
    double h0[3][3]; std::memcpy(h0,cell.hmat,sizeof(h0));
    rigid_shift_cfg(z,dx,dy,dz);
    pot_initialize_all();
    if (evaluate(supported_scan_potential())) { bond_set(); refresh_display(); }
    else {
        set_positions(initial); std::memcpy(cell.hmat,h0,sizeof(h0));
        inverse(cell.hmat,cell.hinmat);
        if (evaluate(supported_scan_potential())) { bond_set(); refresh_display(); }
        fl_alert("Shift produced an invalid energy or geometry. Original geometry restored.");
    }
}

int rigid_shift_relax(int maxstep)
{
    if (!stopped_model() || !valid_cell()) return 0;
    if (maxstep<1 || !std::isfinite(gsf_force_tolerance) || gsf_force_tolerance<=0) {
        fl_alert("Invalid relaxation settings. Check Max iterations and Ftol."); return 0;
    }
    // Same constraint as a relaxed GSF point: all atoms move only along z.
    // No cut position is needed for the relaxation of an existing structure.
    const std::vector<unsigned char> all(atom.natom+1,1);
    const auto r=relax_normal(all,maxstep,gsf_force_tolerance,supported_scan_potential());
    if (r.valid) { bond_set(); refresh_display(); }
    std::printf("Manual all-atom z relaxation: Fzmax=%g eV/A, %d steps, %s\n",
        r.max_force,r.iterations,r.converged?"converged":"not converged");
    if (!r.converged) fl_alert("All-atom z relaxation did not converge. See console.");
    return r.iterations;
}
