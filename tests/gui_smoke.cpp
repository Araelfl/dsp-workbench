// SPDX-License-Identifier: GPL-3.0-or-later
// GUI smoke test (QT_QPA_PLATFORM=offscreen): drives the real MainWindow through
// typical and extreme parameters, checks the reported status and saves screenshots.
#include "MainWindow.h"

#include <QApplication>
#include <QDir>
#include <QElapsedTimer>
#include <QPixmap>

#include <cstdio>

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
    };
    const Case cases[] = {
        { 48000, 1000, 4, "STABLE", "gui_default.png" },
        { 48000, 23999.999, 8, "STABLE", "gui_near_nyquist.png" },
        { 1, 0.001, 32, "STABLE", "gui_order32.png" },
        { 48000, 1000, 1, "STABLE", nullptr },
        { 44100, 11025, 5, "STABLE", nullptr },
        { 1e9, 1, 32, "UNSTABLE", "gui_unstable.png" },
        { 48000, 1e9, 4, "STABLE", nullptr }, // fc clamped below Nyquist by the spin box
    };
    int failures = 0;
    for (const Case &c : cases) {
        QElapsedTimer t;
        t.start();
        w.setParameters(c.fs, c.fc, c.order);
        w.repaint(); // synchronous paint so the timing includes rendering
        const QString s = w.summaryText();
        const bool ok = s.contains(QString::fromLatin1(" ") + c.expect);
        std::printf("fs=%g fc=%g N=%d: %s (%lld ms)\n", c.fs, c.fc, c.order, ok ? "ok" : "FAIL",
                    static_cast<long long>(t.elapsed()));
        if (!ok) {
            ++failures;
            std::printf("%s\n", qPrintable(s));
        }
        if (c.png)
            w.grab().save(out.filePath(QString::fromLatin1(c.png)));
    }
    return failures != 0;
}
