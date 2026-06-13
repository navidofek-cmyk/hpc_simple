#include "Views.h"
#include "turbo.h"

#include <QPainter>
#include <QMouseEvent>
#include <QWheelEvent>
#include <QPolygonF>
#include <algorithm>
#include <array>
#include <cmath>

// ===========================================================================
// FieldView — 2D slice heatmap (+ optional vectors / streamlines)
// ===========================================================================
void FieldView::paintEvent(QPaintEvent*) {
    QPainter g(this);
    g.fillRect(rect(), QColor(25, 25, 28));
    if (slice_.w == 0) {
        g.setPen(Qt::lightGray);
        g.drawText(rect(), Qt::AlignCenter, "no data — spusť solver nebo načti VTK");
        return;
    }
    const int pad = 8, barW = 64;
    const double cw = double(width() - barW - 3 * pad) / slice_.w;
    const double ch = double(height() - 2 * pad - 18) / slice_.h;
    const double span = slice_.vmax - slice_.vmin;

    for (int r = 0; r < slice_.h; ++r)
        for (int c = 0; c < slice_.w; ++c) {
            const std::size_t o = std::size_t(r) * slice_.w + c;
            const double x = pad + c * cw;
            const double y = pad + (slice_.h - 1 - r) * ch;  // flip: row 0 at bottom
            QColor col = slice_.solid[o] ? QColor(55, 55, 60)
                                         : turbo((slice_.val[o] - slice_.vmin) / span);
            g.fillRect(QRectF(x, y, cw + 1, ch + 1), col);
        }

    if (showGrid_)   drawGrid(g, pad, cw, ch);
    if (showStream_) drawStreamlines(g, pad, cw, ch);
    if (showVec_)    drawVectors(g, pad, cw, ch);

    // colorbar
    const int bx = width() - barW - pad, by = pad, bh = int((height() - 2 * pad - 18));
    const int bw = 18;
    for (int yy = 0; yy < bh; ++yy) g.fillRect(bx, by + yy, bw, 1, turbo(1.0 - double(yy) / bh));
    g.setPen(Qt::white);
    g.drawRect(bx, by, bw, bh);
    g.drawText(bx + bw + 4, by + 10, QString::number(slice_.vmax, 'g', 3));
    g.drawText(bx + bw + 4, by + bh, QString::number(slice_.vmin, 'g', 3));
    g.drawText(pad, height() - 4, slice_.label);
}

void FieldView::drawVectors(QPainter& g, double pad, double cw, double ch) const {
    const int W = slice_.w, H = slice_.h;
    const int step = std::max(1, W / 24);
    double vmax = 1e-30;
    for (std::size_t o = 0; o < slice_.vecH.size(); ++o)
        vmax = std::max(vmax, std::hypot(slice_.vecH[o], slice_.vecV[o]));
    const double L = 0.85 * step * cw;
    g.setPen(QPen(QColor(235, 235, 235, 200), 1.0));
    for (int r = step / 2; r < H; r += step)
        for (int c = step / 2; c < W; c += step) {
            const std::size_t o = std::size_t(r) * W + c;
            if (slice_.solid[o]) continue;
            const double vu = slice_.vecH[o], vv = slice_.vecV[o];
            const double m = std::hypot(vu, vv);
            if (m < 1e-12) continue;
            const double px = pad + (c + 0.5) * cw;
            const double py = pad + (H - 1 - r + 0.5) * ch;
            const double dx = vu / vmax * L, dy = -vv / vmax * L;  // screen y is down
            const QPointF a(px - dx * 0.5, py - dy * 0.5), b(px + dx * 0.5, py + dy * 0.5);
            g.drawLine(a, b);
            const double ang = std::atan2(dy, dx), ah = 0.3 * std::hypot(dx, dy) + 2;
            g.drawLine(b, b - QPointF(ah * std::cos(ang - 0.4), ah * std::sin(ang - 0.4)));
            g.drawLine(b, b - QPointF(ah * std::cos(ang + 0.4), ah * std::sin(ang + 0.4)));
        }
}

void FieldView::drawGrid(QPainter& g, double pad, double cw, double ch) const {
    const int W = slice_.w, H = slice_.h;
    // thin out the grid for fine meshes so it stays readable (~<=64 lines/axis)
    const int sc = std::max(1, W / 64), sr = std::max(1, H / 64);
    g.setPen(QPen(QColor(235, 235, 240, 150), 1.0));
    const double x0 = pad, y0 = pad, x1 = pad + W * cw, y1 = pad + H * ch;
    for (int c = 0; c <= W; c += sc) { const double x = pad + c * cw; g.drawLine(QPointF(x, y0), QPointF(x, y1)); }
    for (int r = 0; r <= H; r += sr) { const double y = pad + r * ch; g.drawLine(QPointF(x0, y), QPointF(x1, y)); }
}

void FieldView::drawStreamlines(QPainter& g, double pad, double cw, double ch) const {
    const int W = slice_.w, H = slice_.h;
    auto sample = [&](double X, double Y, double& vu, double& vv) -> bool {
        const int ci = std::clamp(int(X), 0, W - 1), ri = std::clamp(int(Y), 0, H - 1);
        const std::size_t o = std::size_t(ri) * W + ci;
        if (slice_.solid[o]) return false;
        vu = slice_.vecH[o]; vv = slice_.vecV[o];
        return true;
    };
    auto toPix = [&](double X, double Y) {
        return QPointF(pad + X * cw, pad + (H - Y) * ch);
    };
    const int seed = std::max(1, W / 14);
    const double ds = 0.5;
    g.setPen(QPen(QColor(245, 245, 250, 150), 1.0));
    for (int sr = seed / 2; sr < H; sr += seed)
        for (int sc = seed / 2; sc < W; sc += seed)
            for (int dir = -1; dir <= 1; dir += 2) {
                double X = sc + 0.5, Y = sr + 0.5;
                QPolygonF line; line << toPix(X, Y);
                for (int n = 0; n < 160; ++n) {
                    double vu, vv;
                    if (!sample(X, Y, vu, vv)) break;
                    const double m = std::hypot(vu, vv);
                    if (m < 1e-9) break;
                    X += dir * vu / m * ds;
                    Y += dir * vv / m * ds;
                    if (X < 0 || X >= W || Y < 0 || Y >= H) break;
                    line << toPix(X, Y);
                }
                if (line.size() > 2) g.drawPolyline(line);
            }
}

// ===========================================================================
// DomainView3D — rotatable wireframe with translucent walls + cut plane
// ===========================================================================
QPointF DomainView3D::project(double x, double y, double z) const {
    const double X = x - 0.5, Y = y - 0.5, Z = z - 0.5;
    const double cy = std::cos(yaw_), sy = std::sin(yaw_);
    const double x1 = X * cy - Y * sy, y1 = X * sy + Y * cy, z1 = Z;
    const double cp = std::cos(pitch_), sp = std::sin(pitch_);
    const double z2 = y1 * sp + z1 * cp;
    const double s  = zoomf_ * std::min(width(), height());
    return QPointF(width() / 2.0 + s * x1, height() / 2.0 - s * z2);
}
double DomainView3D::depth(double x, double y, double z) const {
    const double X = x - 0.5, Y = y - 0.5, Z = z - 0.5;
    const double cy = std::cos(yaw_), sy = std::sin(yaw_);
    const double y1 = X * sy + Y * cy, z1 = Z;
    const double cp = std::cos(pitch_), sp = std::sin(pitch_);
    return y1 * cp - z1 * sp;  // camera depth (larger = farther)
}

void DomainView3D::paintEvent(QPaintEvent*) {
    QPainter g(this);
    g.setRenderHint(QPainter::Antialiasing, true);
    g.fillRect(rect(), QColor(20, 20, 24));

    using P = std::array<double, 3>;
    const P c0{0, 0, 0}, c1{1, 1, 1};
    // 8 corners
    auto corner = [&](int i) -> P {
        return {(i & 1) ? c1[0] : c0[0], (i & 2) ? c1[1] : c0[1], (i & 4) ? c1[2] : c0[2]};
    };
    // 6 faces as corner-index quads
    const int faces[6][4] = {{0,1,3,2},{4,5,7,6},{0,1,5,4},{2,3,7,6},{0,2,6,4},{1,3,7,5}};

    // translucent domain walls, painter's algorithm (far first)
    std::array<int, 6> order{0,1,2,3,4,5};
    std::array<double, 6> fd{};
    for (int f = 0; f < 6; ++f) {
        P cen{0,0,0};
        for (int k = 0; k < 4; ++k) { P c = corner(faces[f][k]); for (int t=0;t<3;++t) cen[t]+=c[t]/4; }
        fd[f] = depth(cen[0], cen[1], cen[2]);
    }
    std::sort(order.begin(), order.end(), [&](int a, int b){ return fd[a] > fd[b]; });
    for (int oi = 0; oi < 6; ++oi) {
        const int f = order[oi];
        QPolygonF poly;
        for (int k = 0; k < 4; ++k) { P c = corner(faces[f][k]); poly << project(c[0],c[1],c[2]); }
        g.setPen(Qt::NoPen);
        g.setBrush(QColor(90, 110, 150, 28));
        g.drawPolygon(poly);
    }

    // cut plane (heatmap of current slice) mapped onto its 3D quad (affine ok:
    // orthographic projection of an axis-aligned plane -> parallelogram)
    if (cutPlane_ >= 0 && !cutImg_.isNull()) {
        P p00, pH, pV;
        const double t = cutPos_;
        if (cutPlane_ == 0)      { p00={0,0,t}; pH={1,0,t}; pV={0,1,t}; }  // XY
        else if (cutPlane_ == 1) { p00={0,t,0}; pH={1,t,0}; pV={0,t,1}; }  // XZ
        else                     { p00={t,0,0}; pH={t,1,0}; pV={t,0,1}; }  // YZ
        const QPointF a = project(p00[0],p00[1],p00[2]);
        const QPointF bH = project(pH[0],pH[1],pH[2]);
        const QPointF bV = project(pV[0],pV[1],pV[2]);
        const double iw = cutImg_.width(), ih = cutImg_.height();
        QTransform tr((bH.x()-a.x())/iw, (bH.y()-a.y())/iw,
                      (bV.x()-a.x())/ih, (bV.y()-a.y())/ih, a.x(), a.y());
        g.save();
        g.setTransform(tr, true);
        g.setOpacity(0.92);
        g.drawImage(0, 0, cutImg_);
        g.restore();

        // mesh ON the cut plane ("řez v síti") — N divisions across the slice
        if (meshMode_ > 0) {
            const int nd = (meshMode_ == 2) ? std::min(gridN_, 256) : std::min(gridN_, 24);
            const P pVH{p00[0] + (pH[0]-p00[0]) + (pV[0]-p00[0]),
                        p00[1] + (pH[1]-p00[1]) + (pV[1]-p00[1]),
                        p00[2] + (pH[2]-p00[2]) + (pV[2]-p00[2])};
            auto lerp = [](const P& a, const P& b, double u) {
                return P{a[0]+u*(b[0]-a[0]), a[1]+u*(b[1]-a[1]), a[2]+u*(b[2]-a[2])};
            };
            auto pj = [&](const P& q) { return project(q[0], q[1], q[2]); };
            g.setPen(QPen(QColor(20, 20, 25, 130), 0.0));
            for (int i = 0; i <= nd; ++i) {
                const double s = double(i) / nd;
                g.drawLine(pj(lerp(p00, pH, s)), pj(lerp(pV, pVH, s)));   // parallel to pV edge
                g.drawLine(pj(lerp(p00, pV, s)), pj(lerp(pH, pVH, s)));   // parallel to pH edge
            }
        }
    }

    auto edge = [&](double x0,double y0,double z0,double x1,double y1,double z1){
        g.drawLine(project(x0,y0,z0), project(x1,y1,z1));
    };
    auto box = [&](double a,double b,double c,double d,double e,double f){
        edge(a,b,c, d,b,c); edge(a,e,c, d,e,c); edge(a,b,f, d,b,f); edge(a,e,f, d,e,f);
        edge(a,b,c, a,e,c); edge(d,b,c, d,e,c); edge(a,b,f, a,e,f); edge(d,b,f, d,e,f);
        edge(a,b,c, a,b,f); edge(d,b,c, d,b,f); edge(a,e,c, a,e,f); edge(d,e,c, d,e,f);
    };

    // computational mesh on the 6 domain faces.
    //   meshMode_ 1 = schéma (coarse, capped at 24 divisions)
    //   meshMode_ 2 = skutečná (true N divisions -> redraws as N changes)
    if (meshMode_ > 0) {
        const int ndiv = (meshMode_ == 2) ? std::min(gridN_, 256) : std::min(gridN_, 24);
        g.setPen(QPen(QColor(110, 150, 200, meshMode_ == 2 ? 70 : 120), 0.0));
        for (int t = 0; t <= ndiv; ++t) {
            const double s = double(t) / ndiv;
            // z=0 and z=1 floors/ceilings
            edge(s,0,0, s,1,0); edge(0,s,0, 1,s,0);
            edge(s,0,1, s,1,1); edge(0,s,1, 1,s,1);
            // y=0 and y=1 walls
            edge(s,0,0, s,0,1); edge(0,0,s, 1,0,s);
            edge(s,1,0, s,1,1); edge(0,1,s, 1,1,s);
            // x=0 and x=1 walls
            edge(0,s,0, 0,s,1); edge(0,0,s, 0,1,s);
            edge(1,s,0, 1,s,1); edge(1,0,s, 1,1,s);
        }
    }

    g.setPen(QPen(QColor(140, 140, 150), 1.4));
    box(0,0,0, 1,1,1);

    // lid arrow (+x on top face)
    g.setPen(QPen(QColor(120, 200, 255), 2));
    g.drawLine(project(0.18,0.5,1.02), project(0.78,0.5,1.02));
    g.drawLine(project(0.78,0.5,1.02), project(0.66,0.44,1.02));
    g.drawLine(project(0.78,0.5,1.02), project(0.66,0.56,1.02));

    // obstacle cubes, back-to-front by centre depth
    struct Cube { double cx, cy, cz, half; };
    Cube cubes[3] = {{0.30,0.30,0.30,0.09}, {0.62,0.60,0.42,0.08}, {0.45,0.32,0.70,0.07}};
    std::array<int,3> co{0,1,2};
    std::sort(co.begin(), co.end(), [&](int a, int b){
        return depth(cubes[a].cx,cubes[a].cy,cubes[a].cz) > depth(cubes[b].cx,cubes[b].cy,cubes[b].cz);
    });
    for (int idx : co) {
        const Cube& c = cubes[idx];
        const double a=c.cx-c.half,b=c.cy-c.half,cc=c.cz-c.half,d=c.cx+c.half,e=c.cy+c.half,f=c.cz+c.half;
        g.setPen(QPen(QColor(240,150,70), 1.6));
        box(a,b,cc, d,e,f);
    }

    g.setPen(Qt::lightGray);
    g.drawText(8, 16, "víko U=1 m/s (+x) • průhledné stěny • řez = aktuální 2D pole • táhni myší / kolečko");
}

void DomainView3D::wheelEvent(QWheelEvent* e) {
    zoomf_ *= (e->angleDelta().y() > 0) ? 1.1 : 1.0 / 1.1;
    zoomf_  = std::clamp(zoomf_, 0.15, 3.0);
    update();
}

#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
#define MOUSE_POS(e) ((e)->position())
#else
#define MOUSE_POS(e) ((e)->localPos())
#endif
void DomainView3D::mousePressEvent(QMouseEvent* e) { last_ = MOUSE_POS(e); }
void DomainView3D::mouseMoveEvent(QMouseEvent* e) {
    const QPointF d = MOUSE_POS(e) - last_;
    last_ = MOUSE_POS(e);
    yaw_   += d.x() * 0.01;
    pitch_ += d.y() * 0.01;
    pitch_  = std::clamp(pitch_, -1.5, 1.5);
    update();
}

// ===========================================================================
// ConvergencePlot — residual vs step, log y
// ===========================================================================
void ConvergencePlot::paintEvent(QPaintEvent*) {
    QPainter g(this);
    g.fillRect(rect(), QColor(28, 28, 32));
    const int L = 58, R = 12, T = 10, B = 26;
    const QRectF area(L, T, width() - L - R, height() - T - B);
    g.setPen(QColor(90, 90, 95));
    g.drawRect(area);
    g.setPen(Qt::lightGray);
    g.drawText(QRectF(0, 0, width(), 14), Qt::AlignHCenter, "konvergence: max|div(u)| vs krok");

    if (pts_.size() < 2) { g.drawText(area, Qt::AlignCenter, "čekám na data…"); return; }
    double xmax = 1, ymin = pts_[0].y(), ymax = pts_[0].y();
    for (const auto& p : pts_) {
        xmax = std::max(xmax, p.x()); ymin = std::min(ymin, p.y()); ymax = std::max(ymax, p.y());
    }
    const double lo = std::floor(std::log10(ymin)), hi = std::ceil(std::log10(ymax));
    auto X = [&](double s){ return area.left() + area.width() * (s / xmax); };
    auto Y = [&](double v){ return area.bottom() - area.height() * (std::log10(v) - lo) / (hi - lo + 1e-12); };

    g.setPen(QColor(60, 60, 66));
    for (double d = lo; d <= hi + 0.5; d += 1.0) {
        const double yy = Y(std::pow(10.0, d));
        g.drawLine(QPointF(area.left(), yy), QPointF(area.right(), yy));
        g.setPen(Qt::lightGray);
        g.drawText(QRectF(0, yy - 7, L - 4, 14), Qt::AlignRight | Qt::AlignVCenter, QString("1e%1").arg(int(d)));
        g.setPen(QColor(60, 60, 66));
    }
    g.setPen(Qt::lightGray);
    g.drawText(QRectF(area.left(), height() - 16, area.width(), 14), Qt::AlignHCenter,
               QString("krok 0 … %1").arg(int(xmax)));
    QPolygonF poly;
    for (const auto& p : pts_) poly << QPointF(X(p.x()), Y(p.y()));
    g.setPen(QPen(QColor(120, 220, 140), 2));
    g.drawPolyline(poly);
}
