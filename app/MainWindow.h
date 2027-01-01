// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <QMainWindow>

#include <vector>

class QApplication;
class QComboBox;
class QDoubleSpinBox;
class QFormLayout;
class QLabel;
class QPlainTextEdit;
class QSpinBox;
class PlotWidget;

// Fusion style + dark palette shared by the application and the GUI smoke test.
void dspwApplyTheme(QApplication &app);

// Sorted frequencies [Hz] in (0, fs/2) at which the response plots are evaluated; f2 > 0
// adds a dense linear part around the band [f1, f2].
std::vector<double> dspwFrequencyGrid(double fs, double f1, double f2 = 0.0);

class MainWindow : public QMainWindow {
public:
    explicit MainWindow(QWidget *parent = nullptr);

    // Set all parameters at once (as a user would) and recompute. type is a dspw_type and
    // family a dspw_family; f2 is used by the band filters only; order is the prototype
    // order N; r > 0 sets Rp (Chebyshev I) or Rs (Chebyshev II) in dB.
    void setParameters(double fs, double fc, int order, int type = 0, double f2 = 0.0, int family = 0,
                       double r = 0.0);
    // Text of the design summary panel (used by tests).
    QString summaryText() const;

private:
    void recompute();
    void updateFields(); // labels, visibility and ranges for the selected family and type

    QFormLayout *form_;
    QComboBox *family_;
    QComboBox *type_;
    QLabel *title_;
    QDoubleSpinBox *fs_;
    QDoubleSpinBox *fc_;  // fc (LP/HP) or lower edge f1 (band)
    QDoubleSpinBox *fc2_; // upper edge f2 (band only)
    QSpinBox *order_;
    QDoubleSpinBox *rp_; // passband ripple Rp [dB] (Chebyshev I)
    QDoubleSpinBox *rs_; // stopband attenuation Rs [dB] (Chebyshev II)
    QLabel *summary_;
    QPlainTextEdit *coeffs_;
    PlotWidget *mag_, *phase_, *pz_, *imp_, *step_;
};
