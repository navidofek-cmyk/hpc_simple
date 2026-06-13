#include "MainWindow.h"
#include "Views.h"
#include "turbo.h"

#include <QCheckBox>
#include <QFileSystemWatcher>
#include <QSettings>
#include <QImage>
#include <QCloseEvent>
#include <cmath>
#include <csignal>   // SIGSTOP / SIGCONT pro pause/resume procesu
#include <QComboBox>
#include <QSpinBox>
#include <QDoubleSpinBox>
#include <QLineEdit>
#include <QPushButton>
#include <QSlider>
#include <QLabel>
#include <QPlainTextEdit>
#include <QFormLayout>
#include <QHBoxLayout>
#include <QVBoxLayout>
#include <QGroupBox>
#include <QSplitter>
#include <QTabWidget>
#include <QFileDialog>
#include <QMessageBox>
#include <QDialog>
#include <QListWidget>
#include <QFileInfo>
#include <QDir>
#include <QThread>
#include <QRegularExpression>
#include <QWidget>

MainWindow::MainWindow(QWidget* parent) : QMainWindow(parent) {
    // ---- launcher panel ----------------------------------------------------
    solverBox_ = new QComboBox;
    solverBox_->addItems({"SOR (OpenMP)", "Multigrid (OpenMP)", "MPI + OpenMP"});
    nBox_ = new QSpinBox;        nBox_->setRange(16, 256);   nBox_->setValue(64); nBox_->setSingleStep(16);
    reBox_ = new QDoubleSpinBox; reBox_->setRange(1, 100000); reBox_->setValue(100); reBox_->setDecimals(1);
    nstepsBox_ = new QSpinBox;   nstepsBox_->setRange(1, 1000000); nstepsBox_->setValue(2000);
    outEveryBox_ = new QSpinBox; outEveryBox_->setRange(1, 1000000); outEveryBox_->setValue(200);
    const int cores = std::max(1, QThread::idealThreadCount());
    threadsBox_ = new QSpinBox;  threadsBox_->setRange(1, cores); threadsBox_->setValue(cores);
    ranksBox_ = new QSpinBox;    ranksBox_->setRange(1, cores); ranksBox_->setValue(1); ranksBox_->setEnabled(false);
    vcyclesBox_ = new QSpinBox;  vcyclesBox_->setRange(1, 20); vcyclesBox_->setValue(4); vcyclesBox_->setEnabled(false);
    dirEdit_ = new QLineEdit(QDir::currentPath());

    playBtn_ = new QPushButton("▶ Play");
    stopBtn_ = new QPushButton("■ Stop");  stopBtn_->setEnabled(false);
    pauseBtn_ = new QPushButton("⏸ Pause"); pauseBtn_->setEnabled(false);
    auto* loadBtn = new QPushButton("Načíst VTK…");
    auto* latestBtn = new QPushButton("Načíst poslední");
    auto* saveBtn = new QPushButton("Uložit PNG…");
    auto* filesBtn = new QPushButton("Soubory VTK…");
    auto* quitBtn = new QPushButton("Konec");

    auto* form = new QFormLayout;
    form->addRow("Solver", solverBox_);
    form->addRow("N (buňky/strana)", nBox_);
    form->addRow("Re", reBox_);
    form->addRow("kroky", nstepsBox_);
    form->addRow("výstup každých", outEveryBox_);
    form->addRow("OMP vlákna", threadsBox_);
    form->addRow("MPI ranky", ranksBox_);
    form->addRow("V-cykly (MG)", vcyclesBox_);
    auto* browseBtn = new QPushButton("…"); browseBtn->setMaximumWidth(32);
    auto* dirRow = new QHBoxLayout; dirRow->addWidget(dirEdit_); dirRow->addWidget(browseBtn);
    form->addRow("pracovní adresář", dirRow);
    connect(browseBtn, &QPushButton::clicked, this, [this] {
        const QString d = QFileDialog::getExistingDirectory(this, "Vyber pracovní adresář", dirEdit_->text());
        if (!d.isEmpty()) dirEdit_->setText(d);
    });

    auto* btns = new QHBoxLayout;
    btns->addWidget(playBtn_); btns->addWidget(pauseBtn_); btns->addWidget(stopBtn_);
    auto* btns2 = new QHBoxLayout; btns2->addWidget(loadBtn); btns2->addWidget(latestBtn);
    auto* btns3 = new QHBoxLayout; btns3->addWidget(saveBtn); btns3->addWidget(filesBtn);

    auto* panel = new QVBoxLayout;
    launchGroup_ = new QGroupBox("Spouštěč"); launchGroup_->setLayout(form);
    panel->addWidget(launchGroup_);
    panel->addLayout(btns);
    panel->addLayout(btns2);
    panel->addLayout(btns3);

    // view controls
    fieldBox_ = new QComboBox;
    fieldBox_->addItems({"tlak p", "|rychlost|", "u (x)", "v (y)", "w (z)", "překážka"});
    fieldBox_->setCurrentIndex(1);
    planeBox_ = new QComboBox;
    planeBox_->addItems({"XY (z=konst)", "XZ (y=konst)", "YZ (x=konst)"});
    sliceSlider_ = new QSlider(Qt::Horizontal); sliceSlider_->setRange(0, 0);
    sliceLabel_ = new QLabel("—");
    vecChk_    = new QCheckBox("vektory");
    streamChk_ = new QCheckBox("streamlines");
    gridChk_   = new QCheckBox("síť");
    auto* chkRow = new QHBoxLayout;
    chkRow->addWidget(vecChk_); chkRow->addWidget(streamChk_); chkRow->addWidget(gridChk_);
    meshModeBox_ = new QComboBox;
    meshModeBox_->addItems({"vyp", "schéma", "skutečná"});
    auto* vform = new QFormLayout;
    vform->addRow("pole", fieldBox_);
    vform->addRow("rovina", planeBox_);
    vform->addRow("řez", sliceSlider_);
    vform->addRow("překryv 2D", chkRow);
    vform->addRow("3D síť", meshModeBox_);
    vform->addRow("", sliceLabel_);
    auto* vgrp = new QGroupBox("Řez"); vgrp->setLayout(vform);
    panel->addWidget(vgrp);
    panel->addWidget(quitBtn);
    panel->addStretch();

    auto* panelW = new QWidget; panelW->setLayout(panel); panelW->setMaximumWidth(330);

    // ---- views -------------------------------------------------------------
    fieldView_  = new FieldView;
    meshView_   = new FieldView; meshView_->setGrid(true);  // síť je tu vždy zapnutá
    domainView_ = new DomainView3D;
    convPlot_   = new ConvergencePlot;
    logView_    = new QPlainTextEdit; logView_->setReadOnly(true); logView_->setMaximumBlockCount(2000);
    logView_->setMaximumHeight(120);

    auto* tabs = new QTabWidget;
    tabs->addTab(fieldView_, "2D řez");
    tabs->addTab(meshView_, "2D síť");
    tabs->addTab(domainView_, "3D doména");

    auto* rightSplit = new QSplitter(Qt::Vertical);
    rightSplit->addWidget(tabs);
    rightSplit->addWidget(convPlot_);
    rightSplit->addWidget(logView_);
    rightSplit->setStretchFactor(0, 5);
    rightSplit->setStretchFactor(1, 2);
    rightSplit->setStretchFactor(2, 1);

    auto* central = new QWidget;
    auto* h = new QHBoxLayout(central);
    h->addWidget(panelW);
    h->addWidget(rightSplit, 1);
    setCentralWidget(central);
    setWindowTitle("cavity3d — HPC CFD viewer & launcher");
    resize(1200, 800);

    // ---- process -----------------------------------------------------------
    proc_ = new QProcess(this);
    proc_->setProcessChannelMode(QProcess::MergedChannels);

    // ---- wiring ------------------------------------------------------------
    connect(solverBox_, qOverload<int>(&QComboBox::currentIndexChanged), this, &MainWindow::onSolverChanged);
    connect(playBtn_, &QPushButton::clicked, this, &MainWindow::onPlay);
    connect(stopBtn_, &QPushButton::clicked, this, &MainWindow::onStop);
    connect(pauseBtn_, &QPushButton::clicked, this, &MainWindow::onPause);
    connect(loadBtn, &QPushButton::clicked, this, &MainWindow::onLoad);
    connect(saveBtn, &QPushButton::clicked, this, &MainWindow::onSave);
    connect(filesBtn, &QPushButton::clicked, this, &MainWindow::onManageVtk);
    connect(quitBtn, &QPushButton::clicked, this, &QWidget::close);
    connect(fieldBox_, qOverload<int>(&QComboBox::currentIndexChanged), this, &MainWindow::refreshSlice);
    connect(planeBox_, qOverload<int>(&QComboBox::currentIndexChanged), this, &MainWindow::refreshSlice);
    connect(sliceSlider_, &QSlider::valueChanged, this, &MainWindow::refreshSlice);
    connect(sliceSlider_, &QSlider::sliderPressed, this, [this] { draggingSlider_ = true; });
    connect(sliceSlider_, &QSlider::sliderReleased, this, [this] { draggingSlider_ = false; });
    connect(proc_, &QProcess::readyReadStandardOutput, this, &MainWindow::onStdout);
    connect(proc_, &QProcess::finished, this, &MainWindow::onFinished);
    connect(latestBtn, &QPushButton::clicked, this, &MainWindow::loadLatest);
    connect(vecChk_, &QCheckBox::toggled, fieldView_, &FieldView::setVectors);
    connect(streamChk_, &QCheckBox::toggled, fieldView_, &FieldView::setStreamlines);
    connect(gridChk_, &QCheckBox::toggled, fieldView_, &FieldView::setGrid);
    connect(meshModeBox_, qOverload<int>(&QComboBox::currentIndexChanged), domainView_, &DomainView3D::setMeshMode);
    connect(nBox_, qOverload<int>(&QSpinBox::valueChanged), domainView_, &DomainView3D::setGridN);
    connect(nBox_, qOverload<int>(&QSpinBox::valueChanged), this, [this] {
        if (!vtk_.valid()) { setupSlider(); refreshSlice(); }  // update geometry preview
    });

    watcher_ = new QFileSystemWatcher(this);
    connect(watcher_, &QFileSystemWatcher::directoryChanged, this, [this] { loadLatest(); });

    restoreSettings();
    onSolverChanged(solverBox_->currentIndex());
    // sync view toggles with restored state
    domainView_->setGridN(nBox_->value());
    domainView_->setMeshMode(meshModeBox_->currentIndex());
    fieldView_->setGrid(gridChk_->isChecked());
    fieldView_->setVectors(vecChk_->isChecked());
    fieldView_->setStreamlines(streamChk_->isChecked());
    if (QFileInfo::exists(solverDir())) watcher_->addPath(solverDir());
    setupSlider();
    refreshSlice();   // show geometry preview immediately (before any run)
}

QString MainWindow::solverDir() const { return dirEdit_->text(); }

void MainWindow::onSolverChanged(int idx) {
    ranksBox_->setEnabled(idx == 2);    // MPI
    vcyclesBox_->setEnabled(idx == 1);  // Multigrid
}

void MainWindow::onPlay() {
    const QString dir = solverDir();
    const int idx = solverBox_->currentIndex();
    const QString N  = QString::number(nBox_->value());
    const QString Re = QString::number(reBox_->value());
    const QString ns = QString::number(nstepsBox_->value());
    const QString oe = QString::number(outEveryBox_->value());

    QString program;
    QStringList args;
    if (idx == 0) {  // SOR
        program = QDir(dir).absoluteFilePath("cavity3d");
        args = {N, Re, ns, oe};
        vtkPrefix_ = "cavity_";
    } else if (idx == 1) {  // Multigrid
        program = QDir(dir).absoluteFilePath("cavity3d_mg");
        args = {N, Re, ns, oe, QString::number(vcyclesBox_->value())};
        vtkPrefix_ = "cavity_mg_";
    } else {  // MPI
        program = "mpirun";
        args = {"--oversubscribe", "-np", QString::number(ranksBox_->value()),
                QDir(dir).absoluteFilePath("cavity3d_mpi"), N, Re, ns, oe};
        vtkPrefix_ = "cavity_mpi_";
    }
    if (idx != 2 && !QFileInfo::exists(program)) {
        QMessageBox::warning(this, "Chybí binárka",
            QString("Nenašel jsem '%1'.\nZkompiluj solver v pracovním adresáři.").arg(program));
        return;
    }

    QProcessEnvironment env = QProcessEnvironment::systemEnvironment();
    env.insert("OMP_NUM_THREADS", QString::number(threadsBox_->value()));
    proc_->setProcessEnvironment(env);
    proc_->setWorkingDirectory(dir);
    if (watcher_) {
        if (!watcher_->directories().isEmpty()) watcher_->removePaths(watcher_->directories());
        if (QFileInfo::exists(dir)) watcher_->addPath(dir);
    }

    convPlot_->clear();
    logView_->clear();
    lastStep_ = -1;
    logView_->appendPlainText("$ " + program + " " + args.join(' ') +
                              "   [OMP_NUM_THREADS=" + QString::number(threadsBox_->value()) + "]");

    proc_->start(program, args);
    playBtn_->setEnabled(false);
    stopBtn_->setEnabled(true);
    pauseBtn_->setEnabled(true);
    paused_ = false; pauseBtn_->setText("⏸ Pause");
    launchGroup_->setEnabled(false);   // zamraz parametry během běhu
}

void MainWindow::onStop() {
    if (paused_) {  // probuď proces, ať ho lze čistě ukončit
        const qint64 pid = proc_->processId();
        if (pid > 0) ::kill(static_cast<pid_t>(pid), SIGCONT);
        paused_ = false;
    }
    proc_->kill();
}

void MainWindow::onPause() {
    const qint64 pid = proc_->processId();
    if (pid <= 0) return;
    if (!paused_) {
        ::kill(static_cast<pid_t>(pid), SIGSTOP);   // pozastav proces (OS)
        paused_ = true; pauseBtn_->setText("▶ Pokračovat");
        logView_->appendPlainText("[pauza]");
    } else {
        ::kill(static_cast<pid_t>(pid), SIGCONT);   // pokračuj
        paused_ = false; pauseBtn_->setText("⏸ Pause");
        logView_->appendPlainText("[pokračuji]");
    }
}

void MainWindow::onStdout() {
    const QString out = QString::fromUtf8(proc_->readAllStandardOutput());
    static const QRegularExpression reStep(R"(step\s+(\d+))");
    static const QRegularExpression reDiv(R"(max\|div\|\s*=\s*([-+0-9.eE]+))");
    const QStringList lines = out.split('\n', Qt::SkipEmptyParts);
    for (const QString& line : lines) {
        logView_->appendPlainText(line);
        const auto ms = reStep.match(line);
        const auto md = reDiv.match(line);
        if (ms.hasMatch() && md.hasMatch()) {
            const int step = ms.captured(1).toInt();
            const double res = md.captured(1).toDouble();
            convPlot_->addPoint(step, res);
            tryLoadVtk(step);
        }
    }
}

void MainWindow::onFinished(int exitCode, QProcess::ExitStatus) {
    logView_->appendPlainText(QString("[hotovo, exit=%1]").arg(exitCode));
    playBtn_->setEnabled(true);
    stopBtn_->setEnabled(false);
    pauseBtn_->setEnabled(false);
    paused_ = false; pauseBtn_->setText("⏸ Pause");
    launchGroup_->setEnabled(true);    // odemkni parametry po doběhnutí/zastavení
}

void MainWindow::tryLoadVtk(int step) {
    if (step == lastStep_) return;
    if (draggingSlider_) return;  // don't freeze the UI mid-drag with a file parse
    const QString path = QDir(solverDir()).absoluteFilePath(vtkPrefix_ + QString::number(step) + ".vtk");
    if (!QFileInfo::exists(path)) return;
    if (!vtk_.load(path)) return;
    lastStep_ = step;
    setupSlider();
    refreshSlice();
}

void MainWindow::setupSlider() {
    const int N = vtk_.valid() ? vtk_.n() : nBox_->value();
    if (N < 2) return;
    const bool needCenter = (sliceSlider_->maximum() != N - 1) || sliceSlider_->value() >= N;
    sliceSlider_->setRange(0, N - 1);
    if (needCenter) sliceSlider_->setValue(N / 2);
}

// Geometry-only slice (no solution yet): obstacle cross-section built from the
// same 3 cubes as the solvers, so the mesh/řez can be previewed before running.
static VtkData::Slice geometryPreview(int N, int planeIdx, int index) {
    VtkData::Slice s;
    s.w = N; s.h = N;
    s.val.assign(std::size_t(N) * N, 0.0);
    s.vecH.assign(s.val.size(), 0.0);
    s.vecV.assign(s.val.size(), 0.0);
    s.solid.assign(s.val.size(), 0);
    s.vmin = 0.0; s.vmax = 1.0;
    const double h = 1.0 / N;
    struct Cube { double cx, cy, cz, half; };
    const Cube cubes[3] = {{0.30,0.30,0.30,0.09}, {0.62,0.60,0.42,0.08}, {0.45,0.32,0.70,0.07}};
    auto solid = [&](int i, int j, int k) {
        const double x = (i+0.5)*h, y = (j+0.5)*h, z = (k+0.5)*h;
        for (const auto& c : cubes)
            if (std::abs(x-c.cx)<=c.half && std::abs(y-c.cy)<=c.half && std::abs(z-c.cz)<=c.half) return true;
        return false;
    };
    index = std::max(0, std::min(index, N - 1));
    for (int b = 0; b < N; ++b)
        for (int a = 0; a < N; ++a) {
            const bool sol = (planeIdx == 0) ? solid(a, b, index)        // XY
                           : (planeIdx == 1) ? solid(a, index, b)        // XZ
                                             : solid(index, a, b);       // YZ
            s.solid[std::size_t(b) * N + a] = sol ? 1 : 0;
        }
    return s;
}

void MainWindow::refreshSlice() {
    const int idx = sliceSlider_->value();
    const int planeIdx = planeBox_->currentIndex();
    const bool haveField = vtk_.valid();
    const int N = haveField ? vtk_.n() : std::max(2, nBox_->value());
    const double h = haveField ? vtk_.h() : 1.0 / N;
    const char axis = (planeIdx == 0) ? 'k' : (planeIdx == 1) ? 'j' : 'i';
    const double coord = (idx + 0.5) * h;
    sliceLabel_->setText(QString("%1 = %2  (%3 m)").arg(axis).arg(idx).arg(coord, 0, 'f', 3));

    // --- tab "2D síť": vždy jen geometrie (mřížka + průřez překážkami) -------
    auto mesh = geometryPreview(N, planeIdx, idx);
    mesh.label = QString("síť (mesh)  |  řez %1=%2 (%3 m)  |  N=%4")
                     .arg(axis).arg(idx).arg(coord, 0, 'f', 3).arg(N);
    meshView_->setSlice(mesh);

    // --- tab "2D řez": jen proudové pole (nebo „no data" před výpočtem) ------
    VtkData::Slice fld;
    if (haveField) {
        fld = vtk_.slice(static_cast<VtkData::FieldKind>(fieldBox_->currentIndex()),
                         static_cast<VtkData::Plane>(planeIdx), idx);
        fld.label = QString("%1  |  řez %2=%3 (%4 m)  |  rozsah [%5, %6]")
                        .arg(fieldBox_->currentText()).arg(axis).arg(idx)
                        .arg(coord, 0, 'f', 3).arg(fld.vmin, 0, 'g', 3).arg(fld.vmax, 0, 'g', 3);
    }
    fieldView_->setSlice(haveField ? fld : VtkData::Slice{});

    // --- 3D řez rovinou: pole pokud je, jinak geometrie (neutrální) ----------
    const VtkData::Slice& src = haveField ? fld : mesh;
    QImage img(src.w, src.h, QImage::Format_RGB32);
    const double span = src.vmax - src.vmin;
    for (int r = 0; r < src.h; ++r)
        for (int c = 0; c < src.w; ++c) {
            const std::size_t o = std::size_t(r) * src.w + c;
            const QColor col = src.solid[o] ? QColor(55, 55, 60)
                              : (haveField ? turbo((src.val[o] - src.vmin) / span) : QColor(40, 44, 52));
            img.setPixel(c, r, col.rgb());
        }
    domainView_->setSlicePlane(img, planeIdx, (idx + 0.5) / N);
}

QString MainWindow::findLatestVtk() const {
    QDir dir(solverDir());
    // During a run prefer the running solver's own files, so a stale high-step
    // VTK from a previous (different) solver can't outrank the fresh output.
    const QString pat = (proc_->state() != QProcess::NotRunning && !vtkPrefix_.isEmpty())
                            ? vtkPrefix_ + "*.vtk" : QStringLiteral("cavity*.vtk");
    const QStringList files = dir.entryList({pat}, QDir::Files);
    QString best; int bestStep = -1;
    for (const QString& f : files) {
        QString stem = f; stem.chop(4);                  // drop ".vtk"
        const int step = stem.section('_', -1).toInt();  // trailing number
        if (step >= bestStep) { bestStep = step; best = f; }
    }
    return best.isEmpty() ? QString() : dir.absoluteFilePath(best);
}

void MainWindow::loadLatest() {
    if (draggingSlider_) return;  // don't freeze the UI mid-drag with a file parse
    const QString path = findLatestVtk();
    if (path.isEmpty()) return;
    if (!vtk_.load(path)) return;
    setupSlider();
    refreshSlice();
    logView_->appendPlainText("[načteno] " + path);
}

void MainWindow::saveSettings() {
    QSettings s("hpc_simple", "cfd_cube_qt");
    s.setValue("solver", solverBox_->currentIndex());
    s.setValue("N", nBox_->value());
    s.setValue("Re", reBox_->value());
    s.setValue("nsteps", nstepsBox_->value());
    s.setValue("outEvery", outEveryBox_->value());
    s.setValue("threads", threadsBox_->value());
    s.setValue("ranks", ranksBox_->value());
    s.setValue("vcycles", vcyclesBox_->value());
    s.setValue("dir", dirEdit_->text());
    s.setValue("field", fieldBox_->currentIndex());
    s.setValue("plane", planeBox_->currentIndex());
    s.setValue("vectors", vecChk_->isChecked());
    s.setValue("streamlines", streamChk_->isChecked());
    s.setValue("grid", gridChk_->isChecked());
    s.setValue("meshMode", meshModeBox_->currentIndex());
}

void MainWindow::restoreSettings() {
    QSettings s("hpc_simple", "cfd_cube_qt");
    if (!s.contains("N")) return;  // first run: keep defaults
    solverBox_->setCurrentIndex(s.value("solver").toInt());
    nBox_->setValue(s.value("N").toInt());
    reBox_->setValue(s.value("Re").toDouble());
    nstepsBox_->setValue(s.value("nsteps").toInt());
    outEveryBox_->setValue(s.value("outEvery").toInt());
    threadsBox_->setValue(s.value("threads").toInt());
    ranksBox_->setValue(s.value("ranks").toInt());
    vcyclesBox_->setValue(s.value("vcycles").toInt());
    dirEdit_->setText(s.value("dir").toString());
    fieldBox_->setCurrentIndex(s.value("field").toInt());
    planeBox_->setCurrentIndex(s.value("plane").toInt());
    vecChk_->setChecked(s.value("vectors").toBool());
    streamChk_->setChecked(s.value("streamlines").toBool());
    gridChk_->setChecked(s.value("grid").toBool());
    meshModeBox_->setCurrentIndex(s.value("meshMode").toInt());
}

void MainWindow::closeEvent(QCloseEvent* e) {
    saveSettings();
    e->accept();
}

void MainWindow::onLoad() {
    const QString path = QFileDialog::getOpenFileName(this, "Načíst VTK", solverDir(), "VTK (*.vtk)");
    if (path.isEmpty()) return;
    if (!vtk_.load(path)) { QMessageBox::warning(this, "Chyba", "Nepodařilo se načíst VTK."); return; }
    setupSlider();
    refreshSlice();
}

void MainWindow::onSave() {
    const QString path = QFileDialog::getSaveFileName(this, "Uložit PNG", "snapshot.png", "PNG (*.png)");
    if (path.isEmpty()) return;
    fieldView_->grab().save(path);
}

// Malý správce VTK souborů: seznam + načíst / smazat vybrané / smazat vše.
void MainWindow::onManageVtk() {
    QDialog dlg(this);
    dlg.setWindowTitle("Soubory VTK — " + solverDir());
    dlg.resize(460, 360);
    auto* list = new QListWidget(&dlg);
    list->setSelectionMode(QAbstractItemView::ExtendedSelection);

    auto fileName = [](QListWidgetItem* it) -> QString {
        if (!it) return {};
        const QString t = it->text();
        const int p = t.indexOf("   (");
        return (p > 0) ? t.left(p) : QString();
    };
    auto refresh = [&] {
        list->clear();
        const auto files = QDir(solverDir()).entryInfoList({"cavity*.vtk"}, QDir::Files, QDir::Name);
        for (const auto& fi : files)
            list->addItem(QString("%1   (%2 kB)").arg(fi.fileName()).arg(fi.size() / 1024));
        if (files.isEmpty()) { auto* it = new QListWidgetItem("(žádné cavity*.vtk)"); it->setFlags(Qt::NoItemFlags); list->addItem(it); }
    };
    refresh();

    auto* loadB   = new QPushButton("Načíst vybraný");
    auto* delB    = new QPushButton("Smazat vybrané");
    auto* delAllB = new QPushButton("Smazat vše");
    auto* refrB   = new QPushButton("Obnovit");
    auto* closeB  = new QPushButton("Zavřít");

    auto* row = new QHBoxLayout;
    row->addWidget(loadB); row->addWidget(delB); row->addWidget(delAllB);
    row->addWidget(refrB); row->addStretch(); row->addWidget(closeB);
    auto* lay = new QVBoxLayout(&dlg);
    lay->addWidget(list); lay->addLayout(row);

    connect(loadB, &QPushButton::clicked, &dlg, [&] {
        const QString n = fileName(list->currentItem());
        if (n.isEmpty()) return;
        const QString path = QDir(solverDir()).absoluteFilePath(n);
        if (vtk_.load(path)) { lastStep_ = -1; setupSlider(); refreshSlice();
                               logView_->appendPlainText("[načteno] " + path); dlg.accept(); }
    });
    connect(delB, &QPushButton::clicked, &dlg, [&] {
        const auto sel = list->selectedItems();
        if (sel.isEmpty()) return;
        if (QMessageBox::question(&dlg, "Smazat", QString("Smazat %1 vybraných souborů?").arg(sel.size()))
            != QMessageBox::Yes) return;
        QDir dir(solverDir());
        int k = 0;
        for (auto* it : sel) { const QString n = fileName(it); if (!n.isEmpty() && dir.remove(n)) ++k; }
        logView_->appendPlainText(QString("[smazáno %1 VTK]").arg(k));
        refresh();
    });
    connect(delAllB, &QPushButton::clicked, &dlg, [&] {
        const auto files = QDir(solverDir()).entryList({"cavity*.vtk"}, QDir::Files);
        if (files.isEmpty()) return;
        if (QMessageBox::question(&dlg, "Smazat vše", QString("Smazat všech %1 cavity*.vtk?").arg(files.size()))
            != QMessageBox::Yes) return;
        QDir dir(solverDir());
        int k = 0; for (const auto& f : files) if (dir.remove(f)) ++k;
        vtk_ = VtkData{}; lastStep_ = -1; setupSlider(); refreshSlice();  // zpět na náhled geometrie
        logView_->appendPlainText(QString("[smazáno %1 VTK]").arg(k));
        refresh();
    });
    connect(refrB, &QPushButton::clicked, &dlg, [&] { refresh(); });
    connect(closeB, &QPushButton::clicked, &dlg, [&] { dlg.accept(); });

    dlg.exec();
}
