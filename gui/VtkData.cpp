#include "VtkData.h"

#include <QFile>
#include <charconv>
#include <cmath>
#include <string>

// Fast parser: read the whole file once, parse numbers with std::from_chars
// (much faster than QTextStream, and locale-independent). Keeps the UI from
// freezing while loading multi-MB ASCII VTK files.
bool VtkData::load(const QString& path) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) return false;
    const QByteArray bytes = f.readAll();
    const char* cur = bytes.constData();
    const char* const end = cur + bytes.size();

    int dimx = 0, dimy = 0, dimz = 0;
    double sp = 0.0;
    std::size_t ncells = 0;
    n_ = 0; h_ = 0.0;
    p_.clear(); u_.clear(); v_.clear(); w_.clear(); s_.clear();

    auto skipws = [&] {
        while (cur < end && (*cur == ' ' || *cur == '\t' || *cur == '\n' || *cur == '\r')) ++cur;
    };
    auto readDouble = [&](double& x) {
        skipws();
        if (cur >= end) { x = 0.0; return; }
        auto r = std::from_chars(cur, end, x);
        cur = (r.ec == std::errc()) ? r.ptr : end;
    };
    auto readLine = [&](std::string& out) -> bool {
        skipws();
        if (cur >= end) return false;
        const char* s = cur;
        while (cur < end && *cur != '\n' && *cur != '\r') ++cur;
        out.assign(s, cur - s);
        return true;
    };
    auto readBlock = [&](std::vector<double>& v, std::size_t count) {
        v.resize(count);
        for (std::size_t i = 0; i < count; ++i) readDouble(v[i]);
    };
    // pull the first few numbers out of a header line ("DIMENSIONS 65 65 65")
    auto numsInLine = [](const std::string& line, std::size_t skip, double* out, int want) {
        const char* p = line.c_str() + std::min(skip, line.size());
        const char* e = line.c_str() + line.size();
        int k = 0;
        while (k < want && p < e) {
            while (p < e && !((*p >= '0' && *p <= '9') || *p == '-' || *p == '+' || *p == '.')) ++p;
            if (p >= e) break;
            auto r = std::from_chars(p, e, out[k]);
            if (r.ec != std::errc()) break;
            p = r.ptr; ++k;
        }
    };

    std::string line;
    while (readLine(line)) {
        if (line.rfind("DIMENSIONS", 0) == 0) {
            double d[3] = {0, 0, 0}; numsInLine(line, 10, d, 3);
            dimx = int(d[0]); dimy = int(d[1]); dimz = int(d[2]);
        } else if (line.rfind("SPACING", 0) == 0) {
            double d[1] = {0}; numsInLine(line, 7, d, 1); sp = d[0];
        } else if (line.rfind("CELL_DATA", 0) == 0) {
            n_ = dimx - 1; h_ = sp; ncells = std::size_t(n_) * n_ * n_;
        } else if (line.rfind("SCALARS", 0) == 0) {
            std::string lut; readLine(lut);  // skip "LOOKUP_TABLE default"
            if (line.find("pressure") != std::string::npos) {
                readBlock(p_, ncells);
            } else if (line.find("solid") != std::string::npos) {
                std::vector<double> tmp; readBlock(tmp, ncells);
                s_.resize(ncells);
                for (std::size_t i = 0; i < ncells; ++i) s_[i] = (tmp[i] != 0.0) ? 1 : 0;
            } else {
                std::vector<double> tmp; readBlock(tmp, ncells);
            }
        } else if (line.rfind("VECTORS", 0) == 0) {
            u_.resize(ncells); v_.resize(ncells); w_.resize(ncells);
            for (std::size_t i = 0; i < ncells; ++i) { readDouble(u_[i]); readDouble(v_[i]); readDouble(w_[i]); }
        }
    }
    return n_ > 0 && !p_.empty();
}

double VtkData::cell(FieldKind fk, int i, int j, int k) const {
    const std::size_t o = idx(i, j, k);
    switch (fk) {
        case FieldKind::Pressure: return p_.empty() ? 0.0 : p_[o];
        case FieldKind::VelU:     return u_.empty() ? 0.0 : u_[o];
        case FieldKind::VelV:     return v_.empty() ? 0.0 : v_[o];
        case FieldKind::VelW:     return w_.empty() ? 0.0 : w_[o];
        case FieldKind::VelMag:
            return (u_.empty()) ? 0.0 : std::sqrt(u_[o] * u_[o] + v_[o] * v_[o] + w_[o] * w_[o]);
        case FieldKind::Solid:    return s_.empty() ? 0.0 : double(s_[o]);
    }
    return 0.0;
}

VtkData::Slice VtkData::slice(FieldKind fk, Plane pl, int index) const {
    Slice s;
    if (!valid()) return s;
    index = std::max(0, std::min(index, n_ - 1));

    // In-plane velocity components for the two slice axes (H = width, V = height).
    const FieldKind ipH = (pl == Plane::YZ) ? FieldKind::VelV : FieldKind::VelU;
    const FieldKind ipV = (pl == Plane::XY) ? FieldKind::VelV : FieldKind::VelW;

    s.w = n_; s.h = n_;
    s.val.assign(std::size_t(s.w) * s.h, 0.0);
    s.vecH.assign(s.val.size(), 0.0);
    s.vecV.assign(s.val.size(), 0.0);
    s.solid.assign(s.val.size(), 0);

    auto put = [&](int a, int b, int i, int j, int k) {
        const std::size_t o = std::size_t(b) * s.w + a;
        s.val[o]   = cell(fk, i, j, k);
        s.vecH[o]  = cell(ipH, i, j, k);
        s.vecV[o]  = cell(ipV, i, j, k);
        s.solid[o] = s_.empty() ? 0 : s_[idx(i, j, k)];
    };

    if (pl == Plane::XY) {           // fix k = index; axes (i -> x, j -> y)
        for (int j = 0; j < n_; ++j) for (int i = 0; i < n_; ++i) put(i, j, i, j, index);
    } else if (pl == Plane::XZ) {    // fix j = index; axes (i -> x, k -> z)
        for (int k = 0; k < n_; ++k) for (int i = 0; i < n_; ++i) put(i, k, i, index, k);
    } else {                         // YZ: fix i = index; axes (j -> y, k -> z)
        for (int k = 0; k < n_; ++k) for (int j = 0; j < n_; ++j) put(j, k, index, j, k);
    }

    // Value range over non-solid cells (solids drawn separately).
    bool any = false;
    for (std::size_t t = 0; t < s.val.size(); ++t) {
        if (s.solid[t]) continue;
        if (!any) { s.vmin = s.vmax = s.val[t]; any = true; }
        else { s.vmin = std::min(s.vmin, s.val[t]); s.vmax = std::max(s.vmax, s.val[t]); }
    }
    if (!any || s.vmax - s.vmin < 1e-30) { s.vmin = 0.0; s.vmax = 1.0; }
    return s;
}
