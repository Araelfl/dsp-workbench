// SPDX-License-Identifier: GPL-3.0-or-later
#include "MainWindow.h"

#include "PlotWidget.h"
#include "dspw/dspw.h"

#include <QApplication>
#include <QDoubleSpinBox>
#include <QFontDatabase>
#include <QFormLayout>
#include <QGridLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QPlainTextEdit>
#include <QSignalBlocker>
#include <QSpinBox>
#include <QStatusBar>
#include <QStyleFactory>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr int kFreqPoints = 2048;

const QColor cMag(0xe8, 0xa3, 0x3d);   // amber
const QColor cPhase(0x5f, 0xb3, 0xe0); // cyan
const QColor cPole(0xe0, 0x60, 0x5a);  // red
const QColor cZero(0x5f, 0xb3, 0xe0);
const QColor cStep(0x8f, 0xc9, 0x70);  // green
const QColor cRef(0x7a, 0x80, 0x87);   // reference lines

QLabel *heading(const QString &text)
{
    auto *l = new QLabel(text);
    QFont f = l->font();
    f.setBold(true);
    f.setPointSizeF(f.pointSizeF() * 0.85);
    f.setLetterSpacing(QFont::AbsoluteSpacing, 1.0);
    l->setFont(f);
    l->setForegroundRole(QPalette::PlaceholderText);
    return l;
}

} // namespace

void dspwApplyTheme(QApplication &app)
{
    app.setStyle(QStyleFactory::create(QStringLiteral("Fusion")));
    const QColor window(0x1d, 0x1e, 0x20), base(0x14, 0x15, 0x16), button(0x2a, 0x2c, 0x2f);
    const QColor text(0xd6, 0xd8, 0xdb), dim(0x86, 0x8b, 0x92), highlight(0x35, 0x6f, 0x94);
    QPalette p;
    p.setColor(QPalette::Window, window);
    p.setColor(QPalette::WindowText, text);
    p.setColor(QPalette::Base, base);
    p.setColor(QPalette::AlternateBase, window);
    p.setColor(QPalette::Text, text);
    p.setColor(QPalette::Button, button);
    p.setColor(QPalette::ButtonText, text);
    p.setColor(QPalette::BrightText, Qt::white);
    p.setColor(QPalette::Highlight, highlight);
    p.setColor(QPalette::HighlightedText, Qt::white);
    p.setColor(QPalette::ToolTipBase, base);
    p.setColor(QPalette::ToolTipText, text);
    p.setColor(QPalette::PlaceholderText, dim);
    p.setColor(QPalette::Light, button.lighter(130));
    p.setColor(QPalette::Midlight, button.lighter(115));
    p.setColor(QPalette::Mid, button.darker(120));
    p.setColor(QPalette::Dark, window.darker(130));
    p.setColor(QPalette::Shadow, Qt::black);
    for (auto role : { QPalette::WindowText, QPalette::Text, QPalette::ButtonText })
        p.setColor(QPalette::Disabled, role, dim);
    app.setPalette(p);
}

std::vector<double> dspwFrequencyGrid(double fs, double fc)
{
    // Linear grid merged with a log grid from fc/1000: the log part keeps the transition
    // band resolved when fc << fs. Nyquist itself is excluded (zero of H).
    std::vector<double> fr;
    fr.reserve(2 * kFreqPoints);
    const double fLo = 1e-3 * fc, ratio = std::log(0.5 * fs / fLo);
    for (int i = 0; i < kFreqPoints; ++i) {
        fr.push_back(0.5 * fs * i / kFreqPoints);
        fr.push_back(fLo * std::exp(ratio * i / kFreqPoints));
    }
    std::sort(fr.begin(), fr.end());
    return fr;
}

MainWindow::MainWindow(QWidget *parent) : QMainWindow(parent)
{
    setWindowTitle(QStringLiteral("DSP Workbench"));
    const QFont mono = QFontDatabase::systemFont(QFontDatabase::FixedFont);

    // Parameters. Keyboard tracking off: values apply on Enter / focus change / step,
    // so typing "48000" does not pass through fs = 4 and clamp fc.
    fs_ = new QDoubleSpinBox;
    fs_->setRange(1.0, 1e9);
    fs_->setDecimals(3);
    fs_->setValue(48000.0);
    fc_ = new QDoubleSpinBox;
    fc_->setDecimals(3);
    fc_->setRange(0.001, 0.5 * fs_->value() - 0.001);
    fc_->setValue(1000.0);
    order_ = new QSpinBox;
    order_->setRange(1, DSPW_MAX_ORDER);
    order_->setValue(4);
    for (QDoubleSpinBox *s : { fs_, fc_ }) {
        s->setSuffix(QStringLiteral(" Hz"));
        s->setStepType(QAbstractSpinBox::AdaptiveDecimalStepType);
        s->setKeyboardTracking(false);
        s->setAlignment(Qt::AlignRight);
        s->setFont(mono);
    }
    order_->setKeyboardTracking(false);
    order_->setAlignment(Qt::AlignRight);
    order_->setFont(mono);

    auto *form = new QFormLayout;
    form->setLabelAlignment(Qt::AlignLeft);
    form->addRow(QStringLiteral("Sampling frequency  fs"), fs_);
    form->addRow(QStringLiteral("Cutoff (-3.01 dB)  fc"), fc_);
    form->addRow(QStringLiteral("Order  N"), order_);

    summary_ = new QLabel;
    summary_->setFont(mono);
    summary_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    summary_->setAlignment(Qt::AlignTop | Qt::AlignLeft);

    auto *left = new QVBoxLayout;
    left->addWidget(heading(QStringLiteral("BUTTERWORTH LOW-PASS")));
    left->addLayout(form);
    left->addSpacing(12);
    left->addWidget(heading(QStringLiteral("DESIGN")));
    left->addWidget(summary_);
    left->addStretch();
    auto *leftPanel = new QWidget;
    leftPanel->setLayout(left);
    leftPanel->setFixedWidth(330);

    // Plots.
    mag_ = new PlotWidget;
    mag_->setTitle(QStringLiteral("Magnitude response |H(e^jw)|"));
    mag_->setAxisLabels(QStringLiteral("f [Hz]"), QStringLiteral("|H| [dB]"));
    phase_ = new PlotWidget;
    phase_->setTitle(QStringLiteral("Phase response arg H(e^jw), unwrapped"));
    phase_->setAxisLabels(QStringLiteral("f [Hz]"), QStringLiteral("phase [deg]"));
    pz_ = new PlotWidget;
    pz_->setTitle(QStringLiteral("Pole-zero map (z-plane)"));
    pz_->setAxisLabels(QStringLiteral("Re z"), QStringLiteral("Im z"));
    pz_->setEqualAspect(true);
    pz_->setRanges(std::pair(-1.25, 1.25), std::pair(-1.25, 1.25));
    imp_ = new PlotWidget;
    imp_->setTitle(QStringLiteral("Impulse response h[n]"));
    imp_->setAxisLabels(QStringLiteral("n [samples]"), QStringLiteral("h[n]"));
    step_ = new PlotWidget;
    step_->setTitle(QStringLiteral("Step response s[n]"));
    step_->setAxisLabels(QStringLiteral("n [samples]"), QStringLiteral("s[n]"));

    coeffs_ = new QPlainTextEdit;
    coeffs_->setReadOnly(true);
    coeffs_->setFont(mono);
    coeffs_->setFrameShape(QFrame::NoFrame);
    coeffs_->setLineWrapMode(QPlainTextEdit::NoWrap);
    auto *coeffBox = new QWidget;
    auto *cl = new QVBoxLayout(coeffBox);
    cl->setContentsMargins(6, 4, 0, 0);
    cl->addWidget(heading(QStringLiteral("SOS COEFFICIENTS (double, round-trip exact)")));
    cl->addWidget(coeffs_);

    auto *grid = new QGridLayout;
    grid->setSpacing(4);
    grid->addWidget(mag_, 0, 0);
    grid->addWidget(phase_, 0, 1);
    grid->addWidget(pz_, 0, 2);
    grid->addWidget(imp_, 1, 0);
    grid->addWidget(step_, 1, 1);
    grid->addWidget(coeffBox, 1, 2);
    for (int i = 0; i < 3; ++i)
        grid->setColumnStretch(i, 1);
    grid->setRowStretch(0, 1);
    grid->setRowStretch(1, 1);

    auto *central = new QWidget;
    auto *root = new QHBoxLayout(central);
    root->setContentsMargins(8, 8, 8, 4);
    root->addWidget(leftPanel);
    root->addLayout(grid, 1);
    setCentralWidget(central);

    connect(fs_, &QDoubleSpinBox::valueChanged, this, [this](double fs) {
        fc_->setMaximum(0.5 * fs - 0.001); // fc must stay strictly below Nyquist
        recompute();
    });
    connect(fc_, &QDoubleSpinBox::valueChanged, this, [this] { recompute(); });
    connect(order_, &QSpinBox::valueChanged, this, [this] { recompute(); });
    recompute();
}

void MainWindow::setParameters(double fs, double fc, int order)
{
    {
        const QSignalBlocker b1(fs_), b2(fc_), b3(order_);
        fs_->setValue(fs);
        fc_->setMaximum(0.5 * fs_->value() - 0.001);
        fc_->setValue(fc);
        order_->setValue(order);
    }
    recompute();
}

QString MainWindow::summaryText() const { return summary_->text(); }

void MainWindow::recompute()
{
    const double fs = fs_->value(), fc = fc_->value();
    const int order = order_->value();
    dspw_filter f;
    const dspw_status st = dspw_butter_lowpass(&f, fs, fc, order);
    if (st != DSPW_OK && st != DSPW_E_UNSTABLE) {
        const QString msg = QStringLiteral("ERROR  %1").arg(dspw_status_string(st));
        summary_->setText(msg);
        statusBar()->showMessage(msg);
        coeffs_->clear();
        for (PlotWidget *p : { mag_, phase_, pz_, imp_, step_ })
            p->setSeries({});
        return;
    }

    // Frequency response on [0, fs/2): Nyquist itself is a zero of H (undefined phase).
    const std::vector<double> fr = dspwFrequencyGrid(fs, fc);
    const int nf = int(fr.size());
    std::vector<double> db(nf), ph(nf);
    dspw_freqz(&f, fr.data(), fr.size(), db.data(), ph.data());
    QVector<QPointF> magPts(nf), phPts(nf);
    for (int i = 0; i < nf; ++i) {
        magPts[i] = { fr[i], db[i] };
        phPts[i] = { fr[i], ph[i] * 180.0 / kPi };
    }
    const double half = 0.5 * fs, minus3 = -10.0 * std::log10(2.0);
    const double dbLo = -120.0, dbHi = 6.0;
    mag_->setRanges(std::pair(0.0, half), std::pair(dbLo, dbHi));
    mag_->setSeries({
        { QStringLiteral("-3.01 dB"), { { 0.0, minus3 }, { half, minus3 } }, cRef, PlotWidget::Style::Dashed },
        { QStringLiteral("fc = %1 Hz").arg(fc, 0, 'g', 10), { { fc, dbLo }, { fc, dbHi } }, cRef,
          PlotWidget::Style::Dashed },
        { QStringLiteral("|H|"), magPts, cMag, PlotWidget::Style::Line },
    });
    phase_->setRanges(std::pair(0.0, half), std::nullopt);
    phase_->setSeries({
        { QStringLiteral("fc"), { { fc, ph.front() * 180.0 / kPi }, { fc, ph.back() * 180.0 / kPi } },
          cRef, PlotWidget::Style::Dashed },
        { QStringLiteral("arg H"), phPts, cPhase, PlotWidget::Style::Line },
    });

    // Poles and zeros of the realised (stored) coefficients.
    dspw_complex roots[DSPW_MAX_ORDER];
    QVector<QPointF> circle, poles, zeros;
    for (int i = 0; i <= 256; ++i)
        circle.push_back({ std::cos(2 * kPi * i / 256), std::sin(2 * kPi * i / 256) });
    for (int i = 0, n = dspw_poles(&f, roots); i < n; ++i)
        poles.push_back({ roots[i].re, roots[i].im });
    for (int i = 0, n = dspw_zeros(&f, roots); i < n; ++i)
        zeros.push_back({ roots[i].re, roots[i].im });
    pz_->setSeries({
        { QString(), circle, cRef, PlotWidget::Style::Line },
        { QStringLiteral("poles (%1)").arg(poles.size()), poles, cPole, PlotWidget::Style::Cross },
        { QStringLiteral("zeros (%1)").arg(zeros.size()), zeros, cZero, PlotWidget::Style::Circle },
    });

    // Time responses: long enough for the slowest pole to decay by 1e-6 (-120 dB),
    // bounded to keep the plot readable.
    const double r = dspw_max_pole_radius(&f);
    const int nt = (r > 0.0 && r < 1.0)
                       ? int(std::clamp(std::ceil(std::log(1e-6) / std::log(r)), 32.0, 65536.0))
                       : 65536;
    std::vector<double> h(nt), s(nt);
    dspw_impulse_response(&f, h.data(), h.size());
    dspw_step_response(&f, s.data(), s.size());
    QVector<QPointF> hPts(nt), sPts(nt);
    for (int i = 0; i < nt; ++i) {
        hPts[i] = { double(i), h[i] };
        sPts[i] = { double(i), s[i] };
    }
    imp_->setRanges(std::pair(-0.5, nt - 0.5), std::nullopt);
    imp_->setSeries({ { QStringLiteral("h[n]"), hPts, cMag, PlotWidget::Style::Stem } });
    step_->setRanges(std::pair(-0.5, nt - 0.5), std::nullopt);
    step_->setSeries({
        { QStringLiteral("H(1) = 1"), { { 0.0, 1.0 }, { nt - 1.0, 1.0 } }, cRef, PlotWidget::Style::Dashed },
        { QStringLiteral("s[n]"), sPts, cStep, PlotWidget::Style::Stem },
    });

    // Summary.
    const double probe[2] = { 0.0, fc };
    double pdb[2];
    dspw_freqz(&f, probe, 2, pdb, nullptr);
    const bool stable = st == DSPW_OK;
    const auto num = [](double v, int prec = 10) { return QString::number(v, 'g', prec); };
    QStringList lines;
    lines << QStringLiteral("method    bilinear, fc prewarped")
          << QStringLiteral("fc/fs     %1").arg(num(fc / fs))
          << QStringLiteral("Wc        %1 rad/s").arg(num(2.0 * fs * std::tan(kPi * fc / fs)))
          << QStringLiteral("          = 2 fs tan(pi fc/fs)")
          << QStringLiteral("sections  %1 (%2 biquad%3)")
                 .arg(f.n_sections)
                 .arg(order / 2)
                 .arg(order % 2 ? QStringLiteral(" + 1 first-order") : QString())
          << QString()
          << QStringLiteral("status    %1").arg(stable ? QStringLiteral("STABLE")
                                                          : QStringLiteral("UNSTABLE (rounding)"))
          << QStringLiteral("max |p|   %1").arg(num(r, 15))
          << QStringLiteral("1 - max|p| %1").arg(num(1.0 - r, 4))
          << QStringLiteral("|H(0)|    %1 dB").arg(pdb[0], 0, 'f', 9)
          << QStringLiteral("|H(fc)|   %1 dB").arg(pdb[1], 0, 'f', 9)
          << QStringLiteral("time resp %1 samples").arg(nt);
    summary_->setText(lines.join('\n'));
    statusBar()->showMessage(stable ? QStringLiteral("Design OK")
                                    : QString::fromUtf8(dspw_status_string(st)));

    QString c = QStringLiteral("H(z) = prod_k (b0 + b1 z^-1 + b2 z^-2)\n"
                               "            / (1 + a1 z^-1 + a2 z^-2)\n");
    for (int k = 0; k < f.n_sections; ++k) {
        const dspw_biquad &b = f.sos[k];
        c += QStringLiteral("\nk = %1%2\n").arg(k).arg(b.a2 == 0.0 && b.b2 == 0.0 ? "  (first order)" : "");
        const std::pair<const char *, double> rows[] = {
            { "b0", b.b0 }, { "b1", b.b1 }, { "b2", b.b2 }, { "a1", b.a1 }, { "a2", b.a2 }
        };
        for (const auto &[name, v] : rows)
            c += QString::asprintf("  %s = %+.16e\n", name, v);
    }
    coeffs_->setPlainText(c);
}
