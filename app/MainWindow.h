// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <QMainWindow>

class QApplication;
class QDoubleSpinBox;
class QLabel;
class QPlainTextEdit;
class QSpinBox;
class PlotWidget;

// Fusion style + dark palette shared by the application and the GUI smoke test.
void dspwApplyTheme(QApplication &app);

class MainWindow : public QMainWindow {
public:
    explicit MainWindow(QWidget *parent = nullptr);

    // Set all parameters at once (as a user would) and recompute.
    void setParameters(double fs, double fc, int order);
    // Text of the design summary panel (used by tests).
    QString summaryText() const;

private:
    void recompute();

    QDoubleSpinBox *fs_;
    QDoubleSpinBox *fc_;
    QSpinBox *order_;
    QLabel *summary_;
    QPlainTextEdit *coeffs_;
    PlotWidget *mag_, *phase_, *pz_, *imp_, *step_;
};
