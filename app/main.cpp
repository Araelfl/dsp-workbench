// SPDX-License-Identifier: GPL-3.0-or-later
#include "MainWindow.h"

#include <QApplication>

int main(int argc, char **argv)
{
    QApplication app(argc, argv);
    QApplication::setApplicationName(QStringLiteral("DSP Workbench"));
    dspwApplyTheme(app);
    MainWindow w;
    w.resize(1600, 960);
    w.show();
    return app.exec();
}
