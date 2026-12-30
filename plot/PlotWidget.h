// SPDX-License-Identifier: GPL-3.0-or-later
// Minimal 2-D scientific plot: linear axes, 1-2-5 ticks, grid, units, legend.
// Knows nothing about DSP; colours follow the widget palette.
#pragma once

#include <QColor>
#include <QPointF>
#include <QString>
#include <QVector>
#include <QWidget>

#include <optional>
#include <utility>

class PlotWidget : public QWidget {
public:
    enum class Style { Line, Dashed, Stem, Cross, Circle };
    struct Series {
        QString name; // empty: not shown in the legend
        QVector<QPointF> points;
        QColor color;
        Style style = Style::Line;
    };
    using Range = std::optional<std::pair<double, double>>; // nullopt: autoscale

    explicit PlotWidget(QWidget *parent = nullptr);

    void setTitle(const QString &title);
    void setAxisLabels(const QString &x, const QString &y);
    void setRanges(Range x, Range y);
    void setEqualAspect(bool on); // same units per pixel on both axes
    void setSeries(QVector<Series> series);

    QSize sizeHint() const override { return { 420, 300 }; }

protected:
    void paintEvent(QPaintEvent *) override;

private:
    QString title_, xLabel_, yLabel_;
    Range xRange_, yRange_;
    bool equalAspect_ = false;
    QVector<Series> series_;
};
