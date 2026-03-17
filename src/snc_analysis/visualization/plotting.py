\
import numpy as np
from PIL import Image, ImageDraw, ImageFont

def to_rgb(hex_or_tuple):
    if isinstance(hex_or_tuple, tuple): return hex_or_tuple
    s = hex_or_tuple.lstrip("#")
    return tuple(int(s[i:i+2],16) for i in (0,2,4))

class Plotter:
    def __init__(self, cfg: dict):
        self.cfg = cfg
        self.mm = cfg.get("canvas_mm",16)
        self.mm_exp = cfg.get("canvas_mm_expanded",20)
        self.buf = cfg.get("buffer_mm",2)
        self.grid_col = to_rgb(cfg.get("grid_color","#DDDDDD"))
        self.axis_col = to_rgb(cfg.get("axis_color","#000000"))
        self.text_col = to_rgb(cfg.get("text_color","#000000"))
        self.SNCCOL = to_rgb(cfg.get("snc_color","#000000"))
        self.FITCOL = to_rgb(cfg.get("fit_color","#ff8c00"))
        self.snc_w = cfg.get("snc_width_px",3)
        self.fit_w = cfg.get("fit_width_px",3)
        self.vec_w = cfg.get("vec_width_px",2)
        self.dot_r = cfg.get("dot_radius_px",3)
        self.font_title = ImageFont.truetype(self._font_path(), cfg.get("title_font_size",20))
        self.font_axis  = ImageFont.truetype(self._font_path(), cfg.get("axis_font_size",16))
        self.font_tick  = ImageFont.truetype(self._font_path(), cfg.get("tick_font_size",14))
        self.font_leg   = ImageFont.truetype(self._font_path(), cfg.get("legend_font_size",14))
        # pixel geometry
        self.ppmm = 40  # pixels per mm (fixed for consistent spacing)
        self.W = int((self.mm + 2*self.buf) * self.ppmm)
        self.H = int((self.mm + 2*self.buf) * self.ppmm)
        self.origin_px = (self.buf*self.ppmm, self.buf*self.ppmm)  # lower-left in dorsal-up coords after mapping

    def _font_path(self):
        try:
            return "./inputs/DejaVuSans.ttf"
        except Exception:
            return None

    def ensure_bounds(self, arrays):
        # Expand to 20x20 if any element outside base grid
        mm = self.mm
        for arr in arrays:
            if arr is None or len(arr)==0: continue
            xs = arr[:,0]; ys = arr[:,1]
            if xs.min() < -mm/2 or xs.max() > mm/2 or ys.min() < -mm/2 or ys.max() > mm/2:
                self.mm = self.mm_exp
                self.W = int((self.mm + 2*self.buf) * self.ppmm)
                self.H = int((self.mm + 2*self.buf) * self.ppmm)
                self.origin_px = (self.buf*self.ppmm, self.buf*self.ppmm)

    def _layout(self):
        pass

    def map_mm_to_px(self, x, y):
        # Map dorsal-up mm coords to pixels with origin at lower-left of grid area
        ox, oy = self.origin_px
        px = int(round(ox + (x + self.mm/2)*self.ppmm))
        py = int(round(oy + (y + self.mm/2)*self.ppmm))
        # In pixel image, y grows downward; convert
        py = self.H - py
        return (px, py)

    def draw_axes(self, img, d, title):
        # grid
        ox, oy = self.origin_px
        gx0, gy0 = self.map_mm_to_px(-self.mm/2, -self.mm/2)
        gx1, gy1 = self.map_mm_to_px(self.mm/2,  self.mm/2)
        # Draw vertical grid lines
        for k in range(int(-self.mm/2), int(self.mm/2)+1, 1):
            x0,y0 = self.map_mm_to_px(k, -self.mm/2)
            x1,y1 = self.map_mm_to_px(k,  self.mm/2)
            d.line([x0,y0,x1,y1], fill=self.grid_col, width=1)
        # Draw horizontal grid lines
        for k in range(int(-self.mm/2), int(self.mm/2)+1, 1):
            x0,y0 = self.map_mm_to_px(-self.mm/2, k)
            x1,y1 = self.map_mm_to_px( self.mm/2, k)
            d.line([x0,y0,x1,y1], fill=self.grid_col, width=1)
        # Axes
        x0,y0 = self.map_mm_to_px(-self.mm/2, 0)
        x1,y1 = self.map_mm_to_px( self.mm/2, 0)
        d.line([x0,y0,x1,y1], fill=self.axis_col, width=2)
        x0,y0 = self.map_mm_to_px(0, -self.mm/2)
        x1,y1 = self.map_mm_to_px(0,  self.mm/2)
        d.line([x0,y0,x1,y1], fill=self.axis_col, width=2)
        # Title (centered)
        # tw, th = d.textsize(title, font=self.font_title)
        # d.text(((self.W - tw)//2, 8), title, fill=self.text_col, font=self.font_title)
        bbox = d.textbbox((0, 0), title, font=self.font_title)
        tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]

        d.text(((self.W - tw)//2, 8), title, fill=self.text_col, font=self.font_title)
        
        # Axis titles/units
        # x: "x (medial-lateral, mm)"
        x_units = "mm"
        x_unit_pos = self.map_mm_to_px(self.mm/2, -self.mm/2)
        d.text((x_unit_pos[0]-20, x_unit_pos[1]+24), x_units, fill=self.text_col, font=self.font_axis)
        x_title = "x (medial-lateral, mm)"
        # gap of 4 px from units
        d.text((x_unit_pos[0]-20, x_unit_pos[1]+24+self.cfg.get("x_title_gap_px",4)), x_title, fill=self.text_col, font=self.font_axis)
        # y: "y (ventral-dorsal, mm)" with RGBA paste (not strictly needed here; font drawn last)
        y_units = "mm"
        yu_pos = self.map_mm_to_px(-self.mm/2, self.mm/2)
        d.text((yu_pos[0]-40, yu_pos[1]-24), y_units, fill=self.text_col, font=self.font_axis)
        y_title = "y (ventral-dorsal, mm)"
        # place 4 px left of units
        d.text((yu_pos[0]-40 - self.cfg.get("y_title_gap_px",4), yu_pos[1]-24), y_title, fill=self.text_col, font=self.font_axis)

    def legend_ul(self, d, subtype_colors: dict, extra_lines=None):
        pad = self.cfg.get("legend_box_pad_px",8)
        gap = self.cfg.get("legend_line_gap_px",6)
        x = self.cfg.get("legend_ul_margin_px",16)
        y = self.cfg.get("legend_ul_margin_px",16)+30  # below title
        # content size estimate
        lines = []
        for k in sorted(subtype_colors.keys()):
            lines.append((k, subtype_colors[k], 10))
        if extra_lines:
            for name,col,w in extra_lines:
                lines.append((name, col, w))
        # box size
        w = 0; h = 0
        for name,_,_ in lines:
            bbox = d.textbbox((0, 0), name, font=self.font_leg)
            tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
            w = max(w, tw)
            h += th + gap
        box_w = w + pad*2 + 30
        box_h = h + pad*2
        # box
        d.rectangle([x, y, x+box_w, y+box_h], outline=self.axis_col, width=1, fill=None)
        yy = y + pad
        for name,col,wid in lines:
            d.line([x+pad, yy+8, x+pad+20, yy+8], fill=to_rgb(col), width=wid)
            d.text((x+pad+26, yy), name, fill=self.text_col, font=self.font_leg)
            bbox = d.textbbox((0, 0), name, font=self.font_leg)
            tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
            yy += th + gap
