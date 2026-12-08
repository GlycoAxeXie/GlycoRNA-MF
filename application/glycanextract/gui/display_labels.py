"""Display-only chromatogram label placement and peak selection."""
import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets


class PeakLabel(pg.TextItem):
    def __init__(self, owner):
        super().__init__('', anchor=(0, .5), angle=90)
        self.owner = owner
        self.row = None
        self.feature_id = None
        self.setAcceptHoverEvents(True)
        self.setAcceptedMouseButtons(QtCore.Qt.LeftButton)

    def hoverEnterEvent(self, event):
        highlight(self.owner, self.row)

    def hoverLeaveEvent(self, event):
        highlight(self.owner, getattr(self.owner, '_pinned_label_row', None))

    def mouseClickEvent(self, event):
        if self.feature_id is not None:
            self.owner._select_feature_id(self.feature_id)
        event.accept()


def highlight(window, row=None):
    for obj in getattr(window, '_overview_graphics', []):
        obj.setOpacity(.2 if row is not None else 1.)
    old = getattr(window, '_highlight_curve', None)
    if old is not None:
        try:
            window.chrom.removeItem(old)
        except RuntimeError:
            pass
        window._highlight_curve = None
    for i in getattr(window, '_plotted_rows', set()):
        curve = window.curves[i]
        if curve is not None:
            for obj in (curve, *window.fills[i]):
                obj.setOpacity(1. if row is None or i == row else .2)
    if row is not None and row in getattr(window, '_overview_segments', {}):
        x, y = window._overview_segments[row]
        color = window.table.item(row, 1).data(QtCore.Qt.UserRole)
        q = QtGui.QColor(color)
        fill = QtGui.QColor(round(q.red()*.4+255*.6), round(q.green()*.4+255*.6),
                            round(q.blue()*.4+255*.6),
                            int(window.display_options['fill_alpha']) if window.display_options['fill'] else 0)
        item = pg.PlotCurveItem(x, y, pen=pg.mkPen(color, width=2.5), fillLevel=0, brush=fill)
        item.setZValue(999999)
        window.chrom.addItem(item)
        window._highlight_curve = item


def place_label(center, apex, half_width, extent, width, height, occupied, detail=False):
    """Search only a short neighborhood above the measured apex (pixel units)."""
    preferred = apex+4.
    # Vertical lanes come first. Horizontal movement is limited to 20 pixels.
    vertical=(0., 5., 10., 15., 20., 25., 30., 35.) if detail else (0., 5., 10., 15., 20.)
    choices = [(0., dy) for dy in vertical]
    choices += [(dx, dy) for dx in (-10., 10., -20., 20.)
                for dy in vertical]
    for dx, dy in choices:
        x, y = center+dx, preferred+dy
        if x-half_width<0 or x+half_width>width or y<0 or y+extent>height:
            continue
        first=int((x-half_width-20.)//32.)
        last=int((x+half_width+20.)//32.)
        neighbors=(item for bucket in range(first,last+1)
                   for item in occupied.get(bucket,()))
        if all(abs(x-ox)>=half_width+oh+2. or
               y+extent+2.<=oy or oy+oe+2.<=y
               for ox, oy, oh, oe in neighbors):
            return x, y
    return None


def apex_for_row(row, x, y):
    """Anchor labels to this feature's own quantitative apex RT."""
    try:
        rt=float(row.get('quant_apex_rt', float('nan')))
    except (TypeError, ValueError):
        rt=float('nan')
    if np.isfinite(rt) and x[0]<=rt<=x[-1]:
        peak=float(np.interp(rt,x,y))
        if peak>0:
            return rt,peak
    index=int(np.argmax(y))
    return float(x[index]),float(y[index])


def update_labels(window):
    window._label_update_pending = False
    view = window.chrom.getViewBox()
    ranges = view.viewRange()
    focused = getattr(window, '_plot_focus', None) is not None
    signature = (tuple(tuple(x) for x in ranges), view.width(), view.height(),
                 bool(window.display_options.get('labels', True)),
                 tuple(sorted(window._plot_focus or ())), tuple(sorted(window._plotted_rows)))
    if signature==getattr(window, '_label_signature', None):
        return
    window._label_signature = signature
    if focused:
        data = []
        for i in window._plotted_rows:
            curve = window.curves[i]
            if curve is None or not curve.isVisible():
                continue
            x, y = curve.getData()
            if x is not None and y is not None and len(y):
                row=window._display_rows[i]
                apex_rt,peak=apex_for_row(row,x,y)
                data.append((i, apex_rt, peak,
                             str(row.code),
                             window.table.item(i, 1).data(QtCore.Qt.UserRole)))
        for label in window.labels:
            if label is not None:
                label.hide()
    else:
        data = getattr(window, '_overview_label_data', [])
    data = sorted(data, key=lambda item:item[2], reverse=True)
    for label in window._overview_labels:
        label.hide()
    leaders = getattr(window, '_label_leaders', [])
    for leader in leaders:
        leader.hide()

    (lo, hi), (yl, yh) = ranges
    width, height = max(1., view.width()), max(1., view.height())
    span, yspan = max(hi-lo, 1e-12), max(yh-yl, 1e-12)
    occupied = {}
    full_span=max(float(getattr(window,'_overview_full_span',span)),1e-12)
    detail=focused or span<full_span*.45
    global_bins=set()
    used = 0
    for i, apex_rt, peak, code, color in data:
        if not window.display_options.get('labels', True):
            break
        if i in getattr(window,'_overview_segments',{}):
            x,y=window._overview_segments[i]
            apex_rt,peak=apex_for_row(window._display_rows[i],x,y)
        if not (lo<=apex_rt<=hi and yl<=peak<=yh):
            continue
        center=(apex_rt-lo)/span*width
        if not detail and int(center//18.) in global_bins:
            continue
        if focused:
            label = window.labels[i]
            if label is None:
                continue
        else:
            if used==len(window._overview_labels):
                label = PeakLabel(window)
                window.chrom.addItem(label, ignoreBounds=True)
                window._overview_labels.append(label)
            label = window._overview_labels[used]
        if getattr(label, '_caption', None)!=(code, color):
            label.setText(code, color=color)
            label._caption = (code, color)
        label.row = i
        label.feature_id = int(window._display_rows[i].feature_id)
        rect = label.textItem.boundingRect()
        extent = max(1., rect.width()+4.)
        half_width = max(5., rect.height()/2+2.)
        apex_y = (peak-yl)/yspan*height
        placed = place_label(center, apex_y, half_width, extent, width, height, occupied, detail)
        if placed is None:
            # Full view favors legibility; zooming retries every peak. Never
            # push a label toward the top edge or draw a long leader.
            label.hide()
            continue
        x, base = placed
        occupied.setdefault(int(x//32.),[]).append((x, base, half_width, extent))
        if not detail:
            global_bins.add(int(center//18.))
        label.setPos(lo+x/width*span, yl+base/height*yspan)
        label.setZValue(1000000+len(data)-used)
        label.show()
        if used==len(leaders):
            leader = pg.PlotCurveItem(pen=pg.mkPen(color, width=.7))
            window.chrom.addItem(leader, ignoreBounds=True)
            leaders.append(leader)
        leader = leaders[used]
        if abs(x-center)>2.:
            leader.setPen(pg.mkPen(color, width=.7))
            # A local pointer is never longer than 12 screen pixels.
            dx,dy=x-center,base-apex_y
            fraction=min(1.,12./max(1.,float(np.hypot(dx,dy))))
            leader.setData([apex_rt,lo+(center+dx*fraction)/width*span],
                           [peak,yl+(apex_y+dy*fraction)/height*yspan])
            leader.setZValue(999998)
            leader.show()
        else:
            leader.hide()
        used += 1
    window._label_leaders = leaders


def select_at_scene_position(window, scene_pos):
    """Resolve a click on a displayed peak by its unique Feature ID."""
    if not hasattr(window, 'df') or window.df.empty:
        return
    view = window.chrom.getViewBox()
    if not view.sceneBoundingRect().contains(scene_pos):
        return
    point = view.mapSceneToView(scene_pos)
    (xmin, xmax), (ymin, ymax) = view.viewRange()
    sy = max(ymax-ymin, 1e-12)
    clicked_x, clicked_y = float(point.x()), float(point.y())
    height = max(1., view.height())
    hits = []
    for i in window._plotted_rows:
        if window.table.item(i, 0).checkState()!=QtCore.Qt.Checked:
            continue
        if i in getattr(window, '_overview_segments', {}):
            x, y = window._overview_segments[i]
        else:
            curve = window.curves[i]
            if curve is None or not curve.isVisible():
                continue
            x, y = curve.getData()
        if x is None or y is None or len(x)<2 or not(x[0]<=clicked_x<=x[-1]):
            continue
        at = float(np.interp(clicked_x, x, y))
        signal_px, click_px = (at-ymin)/sy*height, (clicked_y-ymin)/sy*height
        if signal_px<4 or click_px < -4 or click_px>signal_px+9:
            continue
        hits.append((abs(click_px-signal_px), -signal_px, i))
    if not hits:
        return
    hits.sort()
    if len(hits)==1 or hits[1][0]-hits[0][0]>7.:
        window._select_feature_id(int(window.df.iloc[hits[0][2]].feature_id))
        return
    menu = QtWidgets.QMenu(window)
    for _, _, i in hits[:30]:
        row = window.df.iloc[i]
        feature_id = int(row.feature_id)
        action = menu.addAction(f'{row.code} | Feature {feature_id} | RT {float(row.rt):.4f} min | z{int(row.charge)}')
        action.setData(feature_id)
    chosen = menu.exec(QtGui.QCursor.pos())
    if chosen is not None:
        window._select_feature_id(int(chosen.data()))
