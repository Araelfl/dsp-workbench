// SPDX-License-Identifier: GPL-3.0-or-later
#include "PlotWidget.h"

#include <QPainter>
#include <QPolygonF>

#include <algorithm>
#include <cmath>

namespace {

// Tick spacing from the 1-2-5 sequence giving about `target` intervals over `span`.
double niceStep(double span, int target)
{
    const double raw = span / target;
    const double mag = std::pow(10.0, std::floor(std::log10(raw)));
    const double n = raw / mag;
    return (n < 1.5 ? 1.0 : n < 3.5 ? 2.0 : n < 7.5 ? 5.0 : 10.0) * mag;
}

// Data extent along one axis, snapped outwards to tick multiples.
std::pair<double, double> autoRange(const QVector<PlotWidget::Series> &all, bool x)
{
    double lo = INFINITY, hi = -INFINITY;
    for (const auto &s : all)
        for (const QPointF &p : s.points) {
            const double v = x ? p.x() : p.y();
            if (std::isfinite(v)) {
                lo = std::min(lo, v);
                hi = std::max(hi, v);
            }
        }
    if (!std::isfinite(lo))
        return { -1.0, 1.0 };
    if (hi - lo <= 1e-12 * std::max(std::abs(lo), std::abs(hi))) {
        const double pad = lo == 0.0 ? 1.0 : 0.1 * std::abs(lo);
        lo -= pad;
        hi += pad;
    }
    const double step = niceStep(hi - lo, 5);
    return { std::floor(lo / step) * step, std::ceil(hi / step) * step };
}

// Enough digits to tell neighbouring ticks apart, fixed notation for ordinary magnitudes.
QString tickLabel(double v, double step)
{
    if (std::abs(v) < 1e-9 * step)
        v = 0.0; // no "-0"
    const double mag = std::max(std::abs(v), step);
    if (step >= 1e-4 && mag < 1e6) {
        const int decimals = std::max(0, int(-std::floor(std::log10(step) + 1e-9)));
        return QString::number(v, 'f', decimals);
    }
    const int digits = int(std::floor(std::log10(mag)) - std::floor(std::log10(step))) + 1;
    return QString::number(v, 'g', std::clamp(digits, 1, 17));
}

} // namespace

PlotWidget::PlotWidget(QWidget *parent) : QWidget(parent)
{
    setMinimumSize(240, 180);
}

void PlotWidget::setTitle(const QString &title) { title_ = title; update(); }

void PlotWidget::setAxisLabels(const QString &x, const QString &y)
{
    xLabel_ = x;
    yLabel_ = y;
    update();
}

void PlotWidget::setRanges(Range x, Range y)
{
    xRange_ = x;
    yRange_ = y;
    update();
}

void PlotWidget::setEqualAspect(bool on) { equalAspect_ = on; update(); }

void PlotWidget::setSeries(QVector<Series> series)
{
    series_ = std::move(series);
    update();
}

void PlotWidget::paintEvent(QPaintEvent *)
{
    QPainter p(this);
    const QPalette &pal = palette();
    const QColor text = pal.color(QPalette::WindowText);
    QColor grid = text;
    grid.setAlpha(40);
    p.fillRect(rect(), pal.color(QPalette::Base));

    QFont tickFont = font();
    tickFont.setPointSizeF(tickFont.pointSizeF() * 0.9);
    const QFontMetrics fm(font()), tfm(tickFont);

    auto [x0, x1] = xRange_.value_or(autoRange(series_, true));
    auto [y0, y1] = yRange_.value_or(autoRange(series_, false));

    // Left margin must fit the widest y tick label; estimate with the range ends.
    double yStep = niceStep(y1 - y0, 5);
    const int yLabelW = std::max({ tfm.horizontalAdvance(tickLabel(y0, yStep)),
                                   tfm.horizontalAdvance(tickLabel(y1, yStep)),
                                   tfm.horizontalAdvance(tickLabel(-std::abs(y1 - y0), yStep)) });
    const int pad = 6;
    const QRect area(fm.height() + yLabelW + 2 * pad, fm.height() + pad,
                     width() - (fm.height() + yLabelW + 3 * pad) - pad,
                     height() - (fm.height() + pad) - (tfm.height() + fm.height() + 2 * pad));
    if (area.width() < 20 || area.height() < 20)
        return;

    if (equalAspect_) {
        const double ux = (x1 - x0) / area.width(), uy = (y1 - y0) / area.height();
        if (ux > uy) {
            const double c = 0.5 * (y0 + y1), h = 0.5 * ux * area.height();
            y0 = c - h;
            y1 = c + h;
        } else {
            const double c = 0.5 * (x0 + x1), h = 0.5 * uy * area.width();
            x0 = c - h;
            x1 = c + h;
        }
        yStep = niceStep(y1 - y0, 5);
    }
    const double xStep = niceStep(x1 - x0, std::max(2, area.width() / 90));

    // Map data -> pixels; clamp far-off values so QPainter never sees huge coordinates.
    auto px = [&](double x) {
        return std::clamp(area.left() + (x - x0) / (x1 - x0) * area.width(),
                          area.left() - 1.0 * area.width(), area.right() + 1.0 * area.width());
    };
    auto py = [&](double y) {
        return std::clamp(area.bottom() - (y - y0) / (y1 - y0) * area.height(),
                          area.top() - 1.0 * area.height(), area.bottom() + 1.0 * area.height());
    };

    // Grid and tick labels.
    p.setFont(tickFont);
    for (double v = std::ceil(x0 / xStep) * xStep; v <= x1 + 1e-9 * xStep; v += xStep) {
        const double x = px(v);
        p.setPen(grid);
        p.drawLine(QPointF(x, area.top()), QPointF(x, area.bottom()));
        p.setPen(text);
        const QString s = tickLabel(v, xStep);
        p.drawText(QPointF(x - tfm.horizontalAdvance(s) / 2.0, area.bottom() + pad + tfm.ascent()), s);
    }
    for (double v = std::ceil(y0 / yStep) * yStep; v <= y1 + 1e-9 * yStep; v += yStep) {
        const double y = py(v);
        p.setPen(grid);
        p.drawLine(QPointF(area.left(), y), QPointF(area.right(), y));
        p.setPen(text);
        const QString s = tickLabel(v, yStep);
        p.drawText(QPointF(area.left() - pad - tfm.horizontalAdvance(s), y + tfm.ascent() / 2.0 - 1), s);
    }

    // Title and axis labels.
    p.setFont(font());
    p.setPen(text);
    p.drawText(QPointF(area.left(), fm.ascent() + 2), title_);
    p.drawText(QPointF(area.center().x() - fm.horizontalAdvance(xLabel_) / 2.0, height() - fm.descent() - 2),
               xLabel_);
    p.save();
    p.translate(fm.ascent() + 2, area.center().y() + fm.horizontalAdvance(yLabel_) / 2.0);
    p.rotate(-90);
    p.drawText(0, 0, yLabel_);
    p.restore();

    // Data.
    p.setClipRect(area);
    p.setRenderHint(QPainter::Antialiasing);
    const double yZero = py(std::clamp(0.0, y0, y1));
    for (const Series &s : series_) {
        // 1 px cosmetic pen: Qt's fast antialiased stroker; wider pens go through the
        // general outline filler, which takes seconds on dense self-overlapping traces.
        QPen pen(s.color, 1.0);
        pen.setCosmetic(true);
        if (s.style == Style::Dashed)
            pen.setStyle(Qt::DashLine);
        p.setPen(pen);
        p.setBrush(Qt::NoBrush);
        // Stems denser than ~3 px would merge into a filled area: draw the samples as a line.
        const bool dense = s.style == Style::Stem && s.points.size() * 3 > area.width();
        if (s.style == Style::Line || s.style == Style::Dashed || dense) {
            // Polylines per finite run: stroking one self-overlapping QPainterPath
            // (e.g. ringing at fs/2) is orders of magnitude slower.
            QPolygonF run;
            for (const QPointF &q : s.points) {
                if (std::isfinite(q.x()) && std::isfinite(q.y())) {
                    run << QPointF(px(q.x()), py(q.y()));
                } else {
                    p.drawPolyline(run);
                    run.clear();
                }
            }
            p.drawPolyline(run);
            continue;
        }
        for (const QPointF &q : s.points) {
            if (!std::isfinite(q.x()) || !std::isfinite(q.y()))
                continue;
            const QPointF d(px(q.x()), py(q.y()));
            switch (s.style) {
            case Style::Stem:
                p.drawLine(QPointF(d.x(), yZero), d);
                p.drawEllipse(d, 2.0, 2.0);
                break;
            case Style::Cross:
                p.drawLine(d + QPointF(-4, -4), d + QPointF(4, 4));
                p.drawLine(d + QPointF(-4, 4), d + QPointF(4, -4));
                break;
            case Style::Circle:
                p.drawEllipse(d, 4.0, 4.0);
                break;
            default:
                break;
            }
        }
    }
    p.setClipping(false);
    p.setRenderHint(QPainter::Antialiasing, false);

    // Frame.
    p.setPen(grid.lighter(250));
    p.setBrush(Qt::NoBrush);
    p.drawRect(area);

    // Legend, top-right inside the plot area.
    QVector<const Series *> named;
    for (const Series &s : series_)
        if (!s.name.isEmpty())
            named.push_back(&s);
    if (named.isEmpty())
        return;
    p.setFont(tickFont);
    int lw = 0;
    for (const Series *s : named)
        lw = std::max(lw, tfm.horizontalAdvance(s->name));
    const int rowH = tfm.height() + 2, sw = 18;
    const QRect box(area.right() - lw - sw - 3 * pad, area.top() + pad, lw + sw + 2 * pad,
                    int(named.size()) * rowH + pad);
    QColor bg = pal.color(QPalette::Base);
    bg.setAlpha(220);
    p.fillRect(box, bg);
    p.setPen(grid.lighter(250));
    p.drawRect(box);
    for (int i = 0; i < named.size(); ++i) {
        const Series &s = *named[i];
        const int cy = box.top() + pad / 2 + i * rowH + rowH / 2;
        const QPointF c(box.left() + pad + sw / 2.0, cy);
        QPen pen(s.color, 1.4);
        if (s.style == Style::Dashed)
            pen.setStyle(Qt::DashLine);
        p.setPen(pen);
        p.setRenderHint(QPainter::Antialiasing);
        if (s.style == Style::Cross) {
            p.drawLine(c + QPointF(-4, -4), c + QPointF(4, 4));
            p.drawLine(c + QPointF(-4, 4), c + QPointF(4, -4));
        } else if (s.style == Style::Circle || s.style == Style::Stem) {
            p.drawEllipse(c, s.style == Style::Stem ? 2.0 : 4.0, s.style == Style::Stem ? 2.0 : 4.0);
        } else {
            p.drawLine(QPointF(box.left() + pad, cy), QPointF(box.left() + pad + sw, cy));
        }
        p.setRenderHint(QPainter::Antialiasing, false);
        p.setPen(text);
        p.drawText(QPointF(box.left() + 2 * pad + sw, cy + tfm.ascent() / 2.0 - 1), s.name);
    }
}
