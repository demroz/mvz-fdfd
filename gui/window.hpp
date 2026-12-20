#pragma once
#include "legacy/canvas.hpp"
#include "legacy/model.hpp"
#include "project.hpp"
#include "view.hpp"
#include <QElapsedTimer>
#include <QMainWindow>
#include <QProcess>
#include <QTemporaryDir>
#include <QTimer>
#include <memory>
class QDoubleSpinBox;
class QSpinBox;
class QLineEdit;
class QPlainTextEdit;
class QComboBox;
class QCheckBox;
class QLabel;
class QListWidget;
class QPushButton;
class QTabWidget;
class QStackedWidget;
class QSlider;
namespace mvz::studio
{
class Window : public QMainWindow
{
    Q_OBJECT
  public:
    explicit Window(QWidget *parent = nullptr);
    bool loadPath(const QString &);
    bool savePath(const QString &);
    void run(bool preview = false);
    void openResults(const QString &);
    bool busy() const
    {
        return process.state() != QProcess::NotRunning;
    }
  signals:
    void jobFinished(bool);

  protected:
    void closeEvent(QCloseEvent *) override;

  private:
    Project project;
    QJsonObject result;
    QString filename;
    bool syncing = false, dirty = false, cancelled = false, previewRun = false;
    std::unique_ptr<QTemporaryDir> job;
    QProcess process;
    QTimer timeout, elapsedTick, phaseTimer;
    QElapsedTimer clock;
    View *view;
    legacy::Canvas *modalCanvas;
    std::unique_ptr<legacy::Results> modalResults;
    QStackedWidget *canvases;
    QTabWidget *settings;
    QLineEdit *name, *worker, *modeWorker, *shapeName;
    std::array<QDoubleSpinBox *, 3> length, step, pml, center, extent;
    std::array<QComboBox *, 3> boundary;
    std::array<QPlainTextEdit *, 3> snaps;
    QDoubleSpinBox *wavelength, *bgN, *bgK, *kx, *ky, *na, *tol, *memory, *shapeN, *shapeK, *slice, *previewZ,
        *targetReal, *targetImag, *pmlReflection, *shiftStrength;
    QSpinBox *restart, *pmlOrder, *iterations, *threads, *ranks, *walltime, *previewNx, *previewNy,
        *modeCount;
    QCheckBox *autoSnap, *saveFields, *showGrid, *equalArrows;
    QComboBox *fieldDisplay, *vectorRegion;
    QSlider *phaseAngle, *vectorDensity;
    QPushButton *animatePhase;
    QLabel *phaseLabel;
    QWidget *vectorBar;
    QComboBox *operatorType, *formulation, *preconditioner, *pol, *method, *shapeKind, *plane, *component,
        *representation, *quantity, *mode, *branch;
    QListWidget *shapes;
    QPlainTextEdit *log;
    QLabel *summary, *notice, *hover, *fieldInfo;
    QPushButton *runButton, *cancelButton, *previewButton;
    QWidget *resultBar;
    void build();
    Project collect() const;
    void sync();
    void changed();
    void shapeChanged();
    void selectShape();
    void refresh();
    void updateField();
    void finish(int, QProcess::ExitStatus);
    void cancel();
    void setBusy(bool);
    bool maybeSave();
    void newProject();
    void save(bool choose);
    void exportHpc();
    void meshDialog();
    void error(const QString &);
    void addShape();
};
} // namespace mvz::studio
