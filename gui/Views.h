// View widgets — all pure QPainter (no OpenGL), so they work over X11 forwarding
// (MobaXterm). FieldView: 2D slice heatmap + vectors/streamlines. DomainView3D:
// rotatable wireframe with translucent walls and the cut plane. ConvergencePlot.
#pragma once
#include <QWidget>
#include <QVector>
#include <QPointF>
#include <QImage>
#include "VtkData.h"

// --- 2D slice heatmap with turbo colormap + colorbar -----------------------
class FieldView : public QWidget {
public:
    explicit FieldView(QWidget* parent = nullptr) : QWidget(parent) { setMinimumSize(320, 320); }
    void setSlice(const VtkData::Slice& s) { slice_ = s; update(); }
    void setVectors(bool on) { showVec_ = on; update(); }
    void setStreamlines(bool on) { showStream_ = on; update(); }
    void setGrid(bool on) { showGrid_ = on; update(); }
    void clear() { slice_ = {}; update(); }

protected:
    void paintEvent(QPaintEvent*) override;

private:
    void drawVectors(QPainter&, double pad, double cw, double ch) const;
    void drawStreamlines(QPainter&, double pad, double cw, double ch) const;
    void drawGrid(QPainter&, double pad, double cw, double ch) const;

    VtkData::Slice slice_;
    bool showVec_ = false, showStream_ = false, showGrid_ = false;
};

// --- 3D wireframe of the domain (translucent walls + obstacles + cut plane) -
class DomainView3D : public QWidget {
public:
    explicit DomainView3D(QWidget* parent = nullptr) : QWidget(parent) { setMinimumSize(320, 320); }
    // img: heatmap of the current slice (pixel (c,r), c=axisH, r=axisV);
    // plane: 0=XY,1=XZ,2=YZ; pos01 in [0,1] = slice position along its normal.
    void setSlicePlane(const QImage& img, int plane, double pos01) {
        cutImg_ = img; cutPlane_ = plane; cutPos_ = pos01; update();
    }
    void clearSlicePlane() { cutPlane_ = -1; update(); }
    void setMeshMode(int m) { meshMode_ = m; update(); }    // 0=off, 1=schéma, 2=skutečná
    void setGridN(int n) { gridN_ = n > 0 ? n : 1; update(); }

protected:
    void paintEvent(QPaintEvent*) override;
    void mousePressEvent(QMouseEvent*) override;
    void mouseMoveEvent(QMouseEvent*) override;
    void wheelEvent(QWheelEvent*) override;

private:
    double  yaw_ = 0.6, pitch_ = 0.45, zoomf_ = 0.55;
    QPointF last_;
    QImage  cutImg_;
    int     cutPlane_ = -1;
    double  cutPos_ = 0.5;
    int     meshMode_ = 0;
    int     gridN_ = 32;

    [[nodiscard]] QPointF project(double x, double y, double z) const;
    [[nodiscard]] double  depth(double x, double y, double z) const;
};

// --- convergence (residual vs step), logarithmic y -------------------------
class ConvergencePlot : public QWidget {
public:
    explicit ConvergencePlot(QWidget* parent = nullptr) : QWidget(parent) { setMinimumHeight(140); }
    void addPoint(int step, double residual) {
        if (residual > 0) pts_.push_back(QPointF(step, residual));
        update();
    }
    void clear() { pts_.clear(); update(); }

protected:
    void paintEvent(QPaintEvent*) override;

private:
    QVector<QPointF> pts_;
};
