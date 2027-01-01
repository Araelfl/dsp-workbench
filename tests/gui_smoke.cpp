// SPDX-License-Identifier: GPL-3.0-or-later
// GUI smoke and regression test (QT_QPA_PLATFORM=offscreen): drives the real MainWindow
// through typical and extreme parameters, checks the reported summary, render time and
// plot output, and saves screenshots.
#include "MainWindow.h"
#include "PlotWidget.h"
#include "dspw/dspw.h"

#include <QApplication>
#include <QDir>
#include <QElapsedTimer>
#include <QImage>
#include <QPixmap>

#include <algorithm>
#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *what)
{
    std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what);
    failures += !ok;
}

int main(int argc, char **argv)
{
    QApplication app(argc, argv);
    dspwApplyTheme(app);
    MainWindow w;
    w.resize(1600, 960);
    w.show();
    const QDir out(argc > 1 ? QString::fromLocal8Bit(argv[1]) : QDir::currentPath());

    struct Case {
        double fs, fc;
        int order;
        const char *expect; // substring of the summary
        const char *png;    // screenshot name or nullptr
        int type = DSPW_LOWPASS;
        double f2 = 0.0;
        int family = DSPW_BUTTERWORTH;
        double r = 0.0; // Rp or Rs [dB]
    };
    const Case cases[] = {
        { 48000, 1000, 4, "status    STABLE", "gui_default.png" },
        { 48000, 23999.999, 8, "status    STABLE", "gui_near_nyquist.png" },
        { 1, 0.001, 32, "status    STABLE", "gui_order32.png" },
        { 48000, 1000, 1, "status    STABLE", nullptr },
        { 44100, 11025, 5, "status    STABLE", nullptr },
        { 1e9, 1, 32, "status    UNSTABLE", "gui_unstable.png" },
        { 48000, 1e9, 4, "status    STABLE", nullptr }, // fc clamped below Nyquist by the spin box
        // Regression (validation.md, issue 5): max|p| = 1 - 6e-12, so the decay length
        // ln(1e-6)/ln(r) ~ 2e12 exceeds INT_MAX; it must clamp to 65536, not overflow.
        { 1e9, 0.001, 1, "time resp 65536 samples", nullptr },
        { 48000, 1000, 4, "N = 4 prototype, 4 final", "gui_highpass.png", DSPW_HIGHPASS },
        { 48000, 1000, 4, "N = 4 prototype, 8 final", "gui_bandpass.png", DSPW_BANDPASS, 2000 },
        { 48000, 1000, 4, "N = 4 prototype, 8 final", "gui_bandstop.png", DSPW_BANDSTOP, 2000 },
        { 48000, 1000, 4, "|H(f0)|  ", nullptr, DSPW_BANDSTOP, 2000 }, // notch probe shown
        { 48000, 1000, 16, "status    STABLE", nullptr, DSPW_BANDPASS, 1001 },   // narrow
        { 48000, 100, 16, "status    STABLE", nullptr, DSPW_BANDSTOP, 23000 },  // wide
        { 48000, 1000, 32, "N = 16 prototype, 32 final", nullptr, DSPW_BANDPASS, 2000 }, // N clamped
        { 48000, 2000, 4, "ERROR", nullptr, DSPW_BANDPASS, 1000 },              // f1 > f2
        { 48000, 23999.999, 8, "status    STABLE", nullptr, DSPW_HIGHPASS },
        { 48000, 1000, 4, "family    Butterworth", nullptr },
        // Chebyshev: the edge probes read -Rp (type I) and -Rs (type II), not -3.01 dB.
        { 48000, 1000, 5, "|H(fc)|   -1.000000000 dB", "gui_cheby1.png", DSPW_LOWPASS, 0, DSPW_CHEBY1, 1.0 },
        { 48000, 1000, 4, "|H(0)|    -1.000000000 dB", nullptr, DSPW_LOWPASS, 0, DSPW_CHEBY1, 1.0 }, // even N
        { 48000, 1000, 5, "|H(fc)|   -40.000000000 dB", "gui_cheby2.png", DSPW_LOWPASS, 0, DSPW_CHEBY2, 40.0 },
        { 48000, 1000, 4, "|H(f1)|   -0.500000000 dB", "gui_cheby1_bandpass.png", DSPW_BANDPASS, 2000,
          DSPW_CHEBY1, 0.5 },
        { 48000, 1000, 4, "|H(f2)|   -60.000000000 dB", "gui_cheby2_bandstop.png", DSPW_BANDSTOP, 2000,
          DSPW_CHEBY2, 60.0 },
        { 48000, 1000, 4, "Rs        80 dB", nullptr, DSPW_HIGHPASS, 0, DSPW_CHEBY2, 80.0 },
        { 48000, 23999.999, 8, "status    STABLE", nullptr, DSPW_HIGHPASS, 0, DSPW_CHEBY1, 3.0 },
        { 48000, 1000, 16, "status    STABLE", nullptr, DSPW_BANDPASS, 1001, DSPW_CHEBY2, 40.0 }, // narrow
        { 48000, 1000, 4, "family    Butterworth", nullptr }, // back to Butterworth
    };
    char msg[256];
    for (const Case &c : cases) {
        w.setParameters(c.fs, c.fc, c.order, c.type, c.f2, c.family, c.r);
        app.processEvents(); // let the layout resize the summary label, as the event loop would
        // Regression (validation.md, issue 4): wide-pen polylines took seconds per frame
        // on dense ringing traces. Render synchronously and bound the time.
        QElapsedTimer t;
        t.start();
        const QPixmap shot = w.grab();
        const qint64 ms = t.elapsed();
        const bool ok = w.summaryText().contains(QString::fromLatin1(c.expect));
        std::snprintf(msg, sizeof msg, "family %d type %d fs=%g fc=%g f2=%g N=%d r=%g: summary has \"%s\"",
                      c.family, c.type, c.fs, c.fc, c.f2, c.order, c.r, c.expect);
        check(ok, msg);
        if (!ok)
            std::printf("%s\n", qPrintable(w.summaryText()));
        std::snprintf(msg, sizeof msg, "fs=%g fc=%g N=%d: rendered in %lld ms (< 1500)", c.fs, c.fc,
                      c.order, static_cast<long long>(ms));
        check(ms < 1500, msg);
        if (c.png)
            shot.save(out.filePath(QString::fromLatin1(c.png)));
    }

    // Regression (validation.md, issue 3): subnormal data made the tick labels ~320
    // characters wide and the plot drew nothing at all, not even its frame.
    {
        PlotWidget p;
        p.resize(400, 300);
        QVector<QPointF> pts;
        for (int i = 0; i < 50; ++i)
            pts.push_back({ double(i), 1e-310 * i });
        p.setSeries({ { QStringLiteral("subnormal"), pts, Qt::yellow, PlotWidget::Style::Line } });
        const QImage img = p.grab().toImage();
        const QRgb bg = p.palette().color(QPalette::Base).rgb();
        int drawn = 0;
        for (int y = 0; y < img.height(); ++y)
            for (int x = 0; x < img.width(); ++x)
                drawn += img.pixel(x, y) != bg;
        std::snprintf(msg, sizeof msg, "subnormal data: %d non-background pixels (> 2000)", drawn);
        check(drawn > 2000, msg);
    }

    // Regression (validation.md, issue 6): a linear grid alone put ~4 points in the
    // transition band of fc = fs/1000; the log part must resolve it.
    {
        const double fs = 1.0, fc = 1e-3;
        const std::vector<double> g = dspwFrequencyGrid(fs, fc);
        const long in_band = std::count_if(g.begin(), g.end(),
                                           [&](double f) { return f >= 0.5 * fc && f <= 2.0 * fc; });
        // DC and Nyquist excluded: the phase of an exact zero (HP, BP at DC) is not its limit.
        const bool sane = std::is_sorted(g.begin(), g.end()) && g.front() > 0.0 && g.back() < 0.5 * fs;
        std::snprintf(msg, sizeof msg, "grid fc/fs=1e-3: %ld points in [fc/2, 2fc] (>= 100), sorted, in (0, fs/2)",
                      in_band);
        check(in_band >= 100 && sane, msg);
    }
    // A band 1 Hz wide at 48 kHz must be resolved too.
    {
        const std::vector<double> g = dspwFrequencyGrid(48000.0, 1000.0, 1001.0);
        const long in_band = std::count_if(g.begin(), g.end(), [](double f) { return f >= 1000.0 && f <= 1001.0; });
        const bool sane = std::is_sorted(g.begin(), g.end()) && g.front() > 0.0 && g.back() < 24000.0;
        std::snprintf(msg, sizeof msg, "grid band [1000, 1001] Hz: %ld points inside (>= 500), sorted, in (0, fs/2)",
                      in_band);
        check(in_band >= 500 && sane, msg);
    }
    return failures != 0;
}
