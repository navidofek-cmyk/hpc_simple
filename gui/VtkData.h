// VtkData — parser for the legacy VTK STRUCTURED_POINTS files written by the
// cavity solvers, plus 2D slice extraction for the viewer.
#pragma once
#include <QString>
#include <vector>

class VtkData {
public:
    enum class FieldKind { Pressure, VelMag, VelU, VelV, VelW, Solid };
    enum class Plane { XY, XZ, YZ };  // XY: fix k; XZ: fix j; YZ: fix i

    struct Slice {
        int                 w = 0, h = 0;       // pixel grid (cells)
        std::vector<double> val;                // size w*h, row-major (axisH fastest)
        std::vector<double> vecH, vecV;         // in-plane velocity components (for glyphs/streamlines)
        std::vector<char>   solid;              // parallel solid mask
        double              vmin = 0, vmax = 1; // value range over the slice
        QString             label;
    };

    [[nodiscard]] bool   load(const QString& path);
    [[nodiscard]] bool   valid() const { return n_ > 0; }
    [[nodiscard]] int    n() const { return n_; }
    [[nodiscard]] double h() const { return h_; }

    [[nodiscard]] int sliceCount(Plane) const { return n_; }
    [[nodiscard]] Slice slice(FieldKind, Plane, int index) const;

private:
    int    n_ = 0;
    double h_ = 0.0;
    std::vector<double> p_, u_, v_, w_;  // size n^3, cell idx = (k*n+j)*n+i
    std::vector<char>   s_;

    [[nodiscard]] std::size_t idx(int i, int j, int k) const { return (std::size_t(k) * n_ + j) * n_ + i; }
    [[nodiscard]] double cell(FieldKind, int i, int j, int k) const;
};
