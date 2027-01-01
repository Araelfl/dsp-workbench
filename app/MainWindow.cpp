// SPDX-License-Identifier: GPL-3.0-or-later
#include "MainWindow.h"

#include "PlotWidget.h"
#include "dspw/dspw.h"

#include <QApplication>
#include <QComboBox>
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

const char *const kTypeNames[] = { "Low-pass", "High-pass", "Band-pass", "Band-stop" };
const char *const kFamilyNames[] = { "Butterworth", "Chebyshev I", "Chebyshev II" }; // dspw_family order

bool isBand(int type) { return type == DSPW_BANDPASS || type == DSPW_BANDSTOP; }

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

std::vector<double> dspwFrequencyGrid(double fs, double f1, double f2)
{
    // Linear grid merged with a log grid from f1/1000: the log part keeps the transition
    // band resolved when f1 << fs. For a band, a linear part over [f1 - bw, f2 + bw] resolves
    // narrow bands and the notch. DC and Nyquist are excluded: H is 0 there for some types
    // and the phase of an exact zero is not its limit (docs/math.md sections 10, 11).
    std::vector<double> fr;
    fr.reserve(3 * kFreqPoints);
    const double half = 0.5 * fs, fLo = 1e-3 * f1, ratio = std::log(half / fLo);
    for (int i = 0; i < kFreqPoints; ++i) {
        fr.push_back(half * (i + 0.5) / kFreqPoints);
        fr.push_back(fLo * std::exp(ratio * i / kFreqPoints));
    }
    if (f2 > f1) {
        const double bw = f2 - f1, lo = std::max(0.0, f1 - bw), hi = std::min(half, f2 + bw);
        for (int i = 1; i < kFreqPoints; ++i)
            fr.push_back(lo + (hi - lo) * i / kFreqPoints);
    }
    std::sort(fr.begin(), fr.end());
    fr.erase(std::remove_if(fr.begin(), fr.end(), [&](double f) { return !(f > 0.0 && f < half); }),
             fr.end());
    return fr;
}

MainWindow::MainWindow(QWidget *parent) : QMainWindow(parent)
{
    setWindowTitle(QStringLiteral("DSP Workbench"));
    const QFont mono = QFontDatabase::systemFont(QFontDatabase::FixedFont);

    // Parameters. Keyboard tracking off: values apply on Enter / focus change / step,
    // so typing "48000" does not pass through fs = 4 and clamp fc.
    family_ = new QComboBox;
    for (const char *n : kFamilyNames)
        family_->addItem(QString::fromLatin1(n));
    type_ = new QComboBox;
    for (const char *n : kTypeNames)
        type_->addItem(QString::fromLatin1(n));
    fs_ = new QDoubleSpinBox;
    fs_->setRange(1.0, 1e9);
    fs_->setDecimals(3);
    fs_->setValue(48000.0);
    fc_ = new QDoubleSpinBox;
    fc_->setDecimals(3);
    fc_->setRange(0.001, 0.5 * fs_->value() - 0.001);
    fc_->setValue(1000.0);
    fc2_ = new QDoubleSpinBox;
    fc2_->setDecimals(3);
    fc2_->setRange(0.001, 0.5 * fs_->value() - 0.001);
    fc2_->setValue(2000.0);
    order_ = new QSpinBox;
    order_->setRange(1, DSPW_MAX_ORDER);
    order_->setValue(4);
    for (QDoubleSpinBox *s : { fs_, fc_, fc2_ }) {
        s->setSuffix(QStringLiteral(" Hz"));
        s->setStepType(QAbstractSpinBox::AdaptiveDecimalStepType);
        s->setKeyboardTracking(false);
        s->setAlignment(Qt::AlignRight);
        s->setFont(mono);
    }
    order_->setKeyboardTracking(false);
    order_->setAlignment(Qt::AlignRight);
    order_->setFont(mono);
    // Passband ripple (Chebyshev I) and stopband attenuation (Chebyshev II): one spin box
    // each, so switching family keeps both values.
    rp_ = new QDoubleSpinBox;
    rp_->setRange(0.001, 200.0);
    rp_->setValue(1.0);
    rs_ = new QDoubleSpinBox;
    rs_->setRange(0.001, 200.0);
    rs_->setValue(40.0);
    for (QDoubleSpinBox *s : { rp_, rs_ }) {
        s->setDecimals(3);
        s->setSuffix(QStringLiteral(" dB"));
        s->setStepType(QAbstractSpinBox::AdaptiveDecimalStepType);
        s->setKeyboardTracking(false);
        s->setAlignment(Qt::AlignRight);
        s->setFont(mono);
    }

    auto *form = new QFormLayout;
    form->setLabelAlignment(Qt::AlignLeft);
    form->addRow(QStringLiteral("Filter family"), family_);
    form->addRow(QStringLiteral("Filter type"), type_);
    form->addRow(QStringLiteral("Sampling frequency  fs"), fs_);
    form->addRow(QStringLiteral("Cutoff (-3.01 dB)  fc"), fc_);
    form->addRow(QStringLiteral("Upper edge (-3.01 dB)  f2"), fc2_);
    form->addRow(QStringLiteral("Prototype order  N"), order_);
    form->addRow(QStringLiteral("Passband ripple  Rp"), rp_);
    form->addRow(QStringLiteral("Stopband attenuation  Rs"), rs_);
    form_ = form;

    summary_ = new QLabel;
    summary_->setFont(mono);
    summary_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    summary_->setAlignment(Qt::AlignTop | Qt::AlignLeft);

    auto *left = new QVBoxLayout;
    title_ = heading(QString());
    left->addWidget(title_);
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
        fc_->setMaximum(0.5 * fs - 0.001); // edges must stay strictly below Nyquist
        fc2_->setMaximum(0.5 * fs - 0.001);
        recompute();
    });
    for (QComboBox *c : { family_, type_ })
        connect(c, &QComboBox::currentIndexChanged, this, [this] {
            updateFields();
            recompute();
        });
    for (QDoubleSpinBox *s : { fc_, fc2_, rp_, rs_ })
        connect(s, &QDoubleSpinBox::valueChanged, this, [this] { recompute(); });
    connect(order_, &QSpinBox::valueChanged, this, [this] { recompute(); });
    updateFields();
    recompute();
}

void MainWindow::updateFields()
{
    const int type = type_->currentIndex(), family = family_->currentIndex();
    const bool band = isBand(type);
    title_->setText(QStringLiteral("%1 %2")
                        .arg(QString::fromLatin1(kFamilyNames[family]), QString::fromLatin1(kTypeNames[type]))
                        .toUpper());
    // The edge frequencies are where |H| crosses the family's characteristic level:
    // -3.01 dB (Butterworth), -Rp at the passband edges (Chebyshev I), -Rs at the
    // stopband edges (Chebyshev II).
    const QString level = family == DSPW_CHEBY1 ? QStringLiteral("-Rp")
                          : family == DSPW_CHEBY2 ? QStringLiteral("-Rs")
                                                  : QStringLiteral("-3.01 dB");
    const QString single = family == DSPW_CHEBY1 ? QStringLiteral("Passband edge")
                           : family == DSPW_CHEBY2 ? QStringLiteral("Stopband edge")
                                                   : QStringLiteral("Cutoff");
    static_cast<QLabel *>(form_->labelForField(fc_))
        ->setText(band ? QStringLiteral("Lower edge (%1)  f1").arg(level)
                       : QStringLiteral("%1 (%2)  fc").arg(single, level));
    static_cast<QLabel *>(form_->labelForField(fc2_))->setText(QStringLiteral("Upper edge (%1)  f2").arg(level));
    // QFormLayout::setRowVisible needs Qt 6.4
    const std::pair<QWidget *, bool> rows[] = { { fc2_, band },
                                                { rp_, family == DSPW_CHEBY1 },
                                                { rs_, family == DSPW_CHEBY2 } };
    for (const auto &[field, visible] : rows) {
        form_->labelForField(field)->setVisible(visible);
        field->setVisible(visible);
    }
    // final order 2N <= DSPW_MAX_ORDER for band filters
    order_->setMaximum(band ? DSPW_MAX_ORDER / 2 : DSPW_MAX_ORDER);
}

void MainWindow::setParameters(double fs, double fc, int order, int type, double f2, int family, double r)
{
    {
        const QSignalBlocker b0(type_), b1(fs_), b2(fc_), b3(order_), b4(fc2_), b5(family_), b6(rp_), b7(rs_);
        family_->setCurrentIndex(family);
        type_->setCurrentIndex(type);
        updateFields();
        fs_->setValue(fs);
        fc_->setMaximum(0.5 * fs_->value() - 0.001);
        fc2_->setMaximum(0.5 * fs_->value() - 0.001);
        fc_->setValue(fc);
        if (f2 > 0.0)
            fc2_->setValue(f2);
        order_->setValue(order);
        if (r > 0.0)
            (family == DSPW_CHEBY2 ? rs_ : rp_)->setValue(r);
    }
    recompute();
}

QString MainWindow::summaryText() const { return summary_->text(); }

void MainWindow::recompute()
{
    const double fs = fs_->value(), fc = fc_->value(), f2 = fc2_->value();
    const int type = type_->currentIndex(), proto = order_->value(), family = family_->currentIndex();
    const bool band = isBand(type);
    const double rdb = family == DSPW_CHEBY1 ? rp_->value() : rs_->value();
    dspw_filter f;
    dspw_status st = DSPW_E_NULL;
    if (family == DSPW_CHEBY1)
        st = dspw_cheby1(&f, dspw_type(type), fs, fc, f2, proto, rdb);
    else if (family == DSPW_CHEBY2)
        st = dspw_cheby2(&f, dspw_type(type), fs, fc, f2, proto, rdb);
    else
        switch (type) {
        case DSPW_LOWPASS: st = dspw_butter_lowpass(&f, fs, fc, proto); break;
        case DSPW_HIGHPASS: st = dspw_butter_highpass(&f, fs, fc, proto); break;
        case DSPW_BANDPASS: st = dspw_butter_bandpass(&f, fs, fc, f2, proto); break;
        case DSPW_BANDSTOP: st = dspw_butter_bandstop(&f, fs, fc, f2, proto); break;
        }
    if (st != DSPW_OK && st != DSPW_E_UNSTABLE) {
        const QString msg = QStringLiteral("ERROR  %1").arg(dspw_status_string(st));
        summary_->setText(msg);
        statusBar()->showMessage(msg);
        coeffs_->clear();
        for (PlotWidget *p : { mag_, phase_, pz_, imp_, step_ })
            p->setSeries({});
        return;
    }

    const int order = f.order; // final order: N (LP/HP) or 2N (band)
    const std::vector<double> fr = dspwFrequencyGrid(fs, fc, band ? f2 : 0.0);
    const int nf = int(fr.size());
    std::vector<double> db(nf), ph(nf);
    dspw_freqz(&f, fr.data(), fr.size(), db.data(), ph.data());
    QVector<QPointF> magPts(nf), phPts(nf);
    for (int i = 0; i < nf; ++i) {
        magPts[i] = { fr[i], db[i] };
        phPts[i] = { fr[i], ph[i] * 180.0 / kPi };
    }
    // Reference line at the characteristic level of the edges (see updateFields).
    const double half = 0.5 * fs, level = family == DSPW_BUTTERWORTH ? -10.0 * std::log10(2.0) : -rdb;
    const QString levelName = family == DSPW_CHEBY1   ? QStringLiteral("-Rp = %1 dB").arg(-rdb, 0, 'g', 6)
                              : family == DSPW_CHEBY2 ? QStringLiteral("-Rs = %1 dB").arg(-rdb, 0, 'g', 6)
                                                      : QStringLiteral("-3.01 dB");
    const double dbLo = std::min(-120.0, level - 40.0), dbHi = 6.0;
    mag_->setRanges(std::pair(0.0, half), std::pair(dbLo, dbHi));
    const auto [phLo, phHi] = std::minmax_element(ph.begin(), ph.end());
    QVector<PlotWidget::Series> magS = { { levelName, { { 0.0, level }, { half, level } }, cRef,
                                           PlotWidget::Style::Dashed } };
    QVector<PlotWidget::Series> phS;
    for (const double e : band ? std::vector<double>{ fc, f2 } : std::vector<double>{ fc }) {
        const QString name = QStringLiteral("%1 = %2 Hz")
                                 .arg(band ? (e == fc ? "f1" : "f2") : "fc")
                                 .arg(e, 0, 'g', 10);
        magS.push_back({ name, { { e, dbLo }, { e, dbHi } }, cRef, PlotWidget::Style::Dashed });
        phS.push_back({ QString(), { { e, *phLo * 180.0 / kPi }, { e, *phHi * 180.0 / kPi } }, cRef,
                        PlotWidget::Style::Dashed });
    }
    magS.push_back({ QStringLiteral("|H|"), magPts, cMag, PlotWidget::Style::Line });
    phS.push_back({ QStringLiteral("arg H"), phPts, cPhase, PlotWidget::Style::Line });
    mag_->setSeries(magS);
    phase_->setRanges(std::pair(0.0, half), std::nullopt);
    phase_->setSeries(phS);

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
    // The step settles to H(1): 0 or 1, or 10^(-Rp/20) for Chebyshev I LP/BS of even order.
    double h1 = 1.0;
    for (int k = 0; k < f.n_sections; ++k) {
        const dspw_biquad &b = f.sos[k];
        h1 *= (b.b0 + b.b1 + b.b2) / (1.0 + b.a1 + b.a2);
    }
    step_->setSeries({
        { QStringLiteral("H(1) = %1").arg(h1, 0, 'g', 10), { { 0.0, h1 }, { nt - 1.0, h1 } }, cRef,
          PlotWidget::Style::Dashed },
        { QStringLiteral("s[n]"), sPts, cStep, PlotWidget::Style::Stem },
    });

    // Summary. Probes: the passband reference (DC, Nyquist or the band centre f0), the
    // edges, and for band-stop the notch at f0.
    const bool stable = st == DSPW_OK;
    const auto num = [](double v, int prec = 10) { return QString::number(v, 'g', prec); };
    const double f0 = band ? fs / kPi * std::atan(std::sqrt(std::tan(kPi * fc / fs) * std::tan(kPi * f2 / fs))) : 0.0;
    std::vector<std::pair<QString, double>> probes;
    switch (type) {
    case DSPW_LOWPASS: probes = { { "|H(0)|   ", 0.0 }, { "|H(fc)|  ", fc } }; break;
    case DSPW_HIGHPASS: probes = { { "|H(fs/2)|", half }, { "|H(fc)|  ", fc } }; break;
    case DSPW_BANDPASS: probes = { { "|H(f0)|  ", f0 }, { "|H(f1)|  ", fc }, { "|H(f2)|  ", f2 } }; break;
    default: probes = { { "|H(0)|   ", 0.0 }, { "|H(f1)|  ", fc }, { "|H(f2)|  ", f2 }, { "|H(f0)|  ", f0 } };
    }
    QStringList lines;
    lines << QStringLiteral("family    %1").arg(QString::fromLatin1(kFamilyNames[family]));
    if (family == DSPW_BUTTERWORTH)
        lines << QStringLiteral("edges     |H| = -3.01 dB (half power)");
    else
        lines << QStringLiteral("%1        %2 dB").arg(family == DSPW_CHEBY1 ? "Rp" : "Rs").arg(num(rdb))
              << QStringLiteral("edges     |H| = -%1 (%2 edges)")
                     .arg(family == DSPW_CHEBY1 ? "Rp" : "Rs", family == DSPW_CHEBY1 ? "passband" : "stopband");
    lines << QStringLiteral("method    bilinear, edges prewarped");
    if (band)
        lines << QStringLiteral("f1/fs     %1").arg(num(fc / fs)) << QStringLiteral("f2/fs     %1").arg(num(f2 / fs))
              << QStringLiteral("f0        %1 Hz").arg(num(f0))
              << QStringLiteral("          = fs/pi atan(sqrt(w1 w2))");
    else
        lines << QStringLiteral("fc/fs     %1").arg(num(fc / fs))
              << QStringLiteral("Wc        %1 rad/s").arg(num(2.0 * fs * std::tan(kPi * fc / fs)))
              << QStringLiteral("          = 2 fs tan(pi fc/fs)");
    lines << QStringLiteral("order     N = %1 prototype, %2 final").arg(proto).arg(order)
          << QStringLiteral("sections  %1 (%2 biquad%3)")
                 .arg(f.n_sections)
                 .arg(order / 2)
                 .arg(order % 2 ? QStringLiteral(" + 1 first-order") : QString())
          << QString()
          << QStringLiteral("status    %1").arg(stable ? QStringLiteral("STABLE")
                                                          : QStringLiteral("UNSTABLE (rounding)"))
          << QStringLiteral("max |p|   %1").arg(num(r, 15))
          << QStringLiteral("1 - max|p| %1").arg(num(1.0 - r, 4));
    for (const auto &[name, fp] : probes) {
        double pdb;
        dspw_freqz(&f, &fp, 1, &pdb, nullptr);
        lines << QStringLiteral("%1 %2 dB").arg(name).arg(pdb, 0, 'f', 9);
    }
    lines << QStringLiteral("time resp %1 samples").arg(nt);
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
