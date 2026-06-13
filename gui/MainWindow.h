#pragma once
#include <QMainWindow>
#include <QProcess>
#include "VtkData.h"

class QComboBox;
class QSpinBox;
class QDoubleSpinBox;
class QLineEdit;
class QPushButton;
class QSlider;
class QLabel;
class QCheckBox;
class QGroupBox;
class QPlainTextEdit;
class QFileSystemWatcher;
class QCloseEvent;
class FieldView;
class DomainView3D;
class ConvergencePlot;

class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    explicit MainWindow(QWidget* parent = nullptr);

protected:
    void closeEvent(QCloseEvent*) override;

private slots:
    void onSolverChanged(int);
    void onPlay();
    void onStop();
    void onPause();
    void onLoad();
    void onSave();
    void onManageVtk();
    void onStdout();
    void onFinished(int exitCode, QProcess::ExitStatus);
    void refreshSlice();

private:
    void  tryLoadVtk(int step);
    void  setupSlider();
    void  loadLatest();
    void  saveSettings();
    void  restoreSettings();
    [[nodiscard]] QString solverDir() const;
    [[nodiscard]] QString findLatestVtk() const;

    // launcher controls
    QComboBox*       solverBox_;
    QSpinBox*        nBox_;
    QDoubleSpinBox*  reBox_;
    QSpinBox*        nstepsBox_;
    QSpinBox*        outEveryBox_;
    QSpinBox*        threadsBox_;
    QSpinBox*        ranksBox_;
    QSpinBox*        vcyclesBox_;
    QLineEdit*       dirEdit_;
    QPushButton*     playBtn_;
    QPushButton*     stopBtn_;
    QPushButton*     pauseBtn_;
    bool             paused_ = false;
    QGroupBox*       launchGroup_;   // zamrzne během výpočtu

    // view controls
    QComboBox*       fieldBox_;
    QComboBox*       planeBox_;
    QSlider*         sliceSlider_;
    QLabel*          sliceLabel_;
    QCheckBox*       vecChk_;
    QCheckBox*       streamChk_;
    QCheckBox*       gridChk_;
    QComboBox*       meshModeBox_;

    // views
    FieldView*       fieldView_;   // proudové pole (heatmapa)
    FieldView*       meshView_;    // síť + průřez překážkami (nezávisle na výpočtu)
    DomainView3D*    domainView_;
    ConvergencePlot* convPlot_;
    QPlainTextEdit*  logView_;

    QProcess*           proc_;
    QFileSystemWatcher* watcher_ = nullptr;
    VtkData             vtk_;
    QString             vtkPrefix_;
    int                 lastStep_ = -1;
    bool                draggingSlider_ = false;
};
