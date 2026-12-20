# matplotlib decorators for CPlot
# strongly inspired by Luis Bernardos ideas

from . import PyTree as CPlot
from . import ColorMaps
import matplotlib.pyplot as plt
import matplotlib
import numpy

#==================================================================
# Set the matplotlib backend to batch (Agg, no X server) or interactive (TkAgg) mode.
#
# IN:
#   batch (boolean): True for batch mode, False for interactive mode
# OUT:
#   None
#==================================================================
def setBatch(batch=True):
    """Set batch mode for matplotlib."""
    if batch: matplotlib.use('Agg') # sans serveur X
    else: matplotlib.use('TkAgg') # avec serveur X

#==================================================================
# Compute the camera state and export resolution for a 2D display of a plane.
# The view must be in the X-Y plane.
#
# IN:
#   xlim (list of 2 floats): x bounds of the 2D window
#   ylim (list of 2 floats): y bounds of the 2D window
#   zplane (float): z position of the 2D plane
#   ppw (int): image width in pixels
# OUT:
#   posCam (tuple): camera position
#   posEye (tuple): eye position
#   dirCam (tuple): camera direction
#   viewAngle (float): camera vertical angle of view in degrees
#   exportResolution (str): image resolution as "ppwxpph"
#==================================================================
def getInfo2DMode(xlim, ylim, zplane, ppw):
    """Get CPlot state info for a 2D display."""
    xmin, xmax = xlim
    ymin, ymax = ylim
    cx = (xmax+xmin)/2.
    cy = (ymax+ymin)/2.
    width = xmax-xmin
    height = ymax-ymin
    pph = int(round((ppw*height)/width)) # pixels per height

    D = max(width, height) # focal length = distance between posCam and posEye
    viewAngle = 2*numpy.arctan(height/(2*D)) # camera's vertical angle of view based on focal length
    viewAngle *= 180./numpy.pi

    posCam = (cx, cy, zplane+D)
    posEye = (cx, cy, zplane)
    dirCam = (0., 1., 0.)
    exportResolution="%dx%d"%(ppw, pph)

    return posCam, posEye, dirCam, viewAngle, exportResolution

#==================================================================
# Set the CPlot state for a 2D display. based on getInfo2DMode
#
# IN:
#   xlim (list of 2 floats): x bounds of the 2D window
#   ylim (list of 2 floats): y bounds of the 2D window
#   zplane (float): z position of the 2D plane
#   ppw (int): image width in pixels
#   offscreen (int): ofscreen mode (1: OSMesa, 2: OpenGL)
# OUT:
#   None
#==================================================================
def set2DMode(xlim, ylim, zplane, ppw, offscreen=2):
    """Set CPlot state for a 2D display."""
    posCam, posEye, dirCam, viewAngle, exportResolution = getInfo2DMode(xlim, ylim, zplane, ppw)

    w, h = exportResolution.split('x')
    CPlot.setState(win=(int(w), int(h)),
                   exportResolution=exportResolution,
                   posCam=posCam,
                   posEye=posEye,
                   dirCam=dirCam,
                   viewAngle=viewAngle,
                   offscreen=offscreen)

    return None

#==================================================================
# Create a matplotlib colormap.
#
# IN:
#   ctype (str): colormap type ('Blue2Red', 'Jet', 'Magma', 'Inferno', 'Viridis',
#       'Plasma', 'Diverging', 'Greys', 'Greens', 'NiceBlue', 'BiColor', 'TriColor', 'MultiColor')
#   colormapC1 (str or list, optional): first color for 'BiColor'/'TriColor' colormaps
#   colormapC2 (str or list, optional): second color for 'BiColor'/'TriColor' colormaps
#   colormapC3 (str or list, optional): third color for 'TriColor' colormaps
#   colormapC (list, optional): list of colors for 'MultiColor' colormaps
#   colors (list, optional): explicit list of (position, RGB) colors (overridden by ctype)
# OUT:
#   cmap (matplotlib colormap): the colormap
#==================================================================
def createColormap(ctype='Blue2Red', colormapC1=None, colormapC2=None, colormapC3=None, colormapC=None, colors=None):
    """Create a matplotlib colormap."""

    if ctype in ['Jet', 'Magma', 'Inferno', 'Viridis', 'Plasma', 'Diverging', 'Greys', 'Greens']:
        colors = ColorMaps.export2MatplotLib2(ColorMaps.cmapDict[ctype])
    elif ctype == 'NiceBlue':
        c1 = matplotlib.colors.to_rgba('#000000')
        c2 = matplotlib.colors.to_rgba('#FFFFFF')
        c3 = matplotlib.colors.to_rgba('#0061A5')
        colors = [(0.00,[c1[0],c1[1],c1[2]]),
                  (0.50,[c3[0],c3[1],c3[2]]),
                  (1.00,[c2[0],c2[1],c2[2]])]
    elif ctype == 'BiColor':
        c1 = colormapC1
        c2 = colormapC2
        colors = [(0.00,[c1[0],c1[1],c1[2]]),
                  (1.00,[c2[0],c2[1],c2[2]])]
    elif ctype == 'TriColor':
        c1 = colormapC1
        c2 = colormapC2
        c3 = colormapC3
        colors = [(0.00,[c1[0],c1[1],c1[2]]),
                  (0.50,[c3[0],c3[1],c3[2]]),
                  (1.00,[c2[0],c2[1],c2[2]])]
    elif ctype == 'MultiColor':
        colors = colormapC
    else: # Blue2Red par defaut
        ctype = 'Blue2Red'
        colors = [(0.00,[0,0,1]),
                  (0.25,[0,1,1]),
                  (0.50,[0,1,0]),
                  (0.75,[1,1,0]),
                  (1.00,[1,0,0])]

    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(ctype, colors)
    return cmap

#==================================================================
# Create a color bar on an existing figure.
#
# IN:
#   fig (matplotlib figure): the figure
#   ax (matplotlib axes): the axes
#   levels (list of 3 int/float, optional): [nlevels, vmin, vmax] of the color scale
#       (default: current CPlot isoScale state)
#   title (str, optional): color bar title
#   cmap (int, str, list or None): matplotlib colormap
#       None (current CPlot state), colormap name (str) or list of colors
#   discrete (boolean): True for a discrete color map
#   location (str): 'right', 'left', 'top' or 'bottom'
#   size (str): size of the color bar (e.g. '3%')
#   pad (float): pad between the axes and the color bar
#   **kwargs:
#       colormapC1 (str, optional): first color (default '#000000')
#       colormapC2 (str, optional): second color (default '#FFFFFF')
#       colormapC3 (str, optional): third color (default '#777777')
#       extend (str, optional): 'neither', 'both', 'min' or 'max' (default 'neither')
#       extendrect (boolean, optional): draw extensions as rectangles (default True)
#       fontsize (int, optional): title font size (default 12)
#       labelsize (int, optional): tick label size (default 10)
#       titlepad (int, optional): title pad (default 12)
#       labelFormat (str, optional): tick label format (default '%.2f')
#       nticks (int, optional): number of ticks (default 5)
# OUT:
#   cbar (matplotlib colorbar): the color bar
#==================================================================
def createColorBar(fig, ax, levels=None, title=None, cmap=None, discrete=False, location='right', size='3%', pad=0.5, **kwargs):
    """Create a color bar and add it to the existing figure."""

    ctype = 'Blue2Red'
    colormapC = None
    colormapC1 = kwargs.get('colormapC1', '#000000')
    if isinstance(colormapC1, str):
        colormapC1 = matplotlib.colors.to_rgba(colormapC1)
    colormapC2 = kwargs.get('colormapC2', '#FFFFFF')
    if isinstance(colormapC2, str):
        colormapC2 = matplotlib.colors.to_rgba(colormapC2)
    colormapC3 = kwargs.get('colormapC3', '#777777')
    if isinstance(colormapC3, str):
        colormapC3 = matplotlib.colors.to_rgba(colormapC3)

    if cmap is None:
        cmap = CPlot.getState('colormap')
        if cmap in [2,3,4,5]:
            ctype = 'BiColor' # BiColorRGB & BiColorHSV
            colormapC1 = CPlot.getState('colormapC1')
            colormapC2 = CPlot.getState('colormapC2')
        elif cmap in [6,7,8,9]:
            ctype = 'TriColor' # TriColorRGB & TriColorHSV
            colormapC1 = CPlot.getState('colormapC1')
            colormapC2 = CPlot.getState('colormapC2')
            colormapC3 = CPlot.getState('colormapC3')
        elif cmap in [10,11,12,13]:
            ctype = 'MultiColor' # MultiColorRGB & MultiColorHSV
            colormapC = CPlot.getState('colormapC')
            colormapC = ColorMaps.export2MatplotLib2(colormapC)
        elif cmap in [14,15]: ctype = 'Diverging'
        else: ctype = 'Blue2Red'
    elif isinstance(cmap, str):
        ctype = cmap
    elif isinstance(cmap, list):
        ctype = 'MultiColor'
        colormapC = cmap

    cmap = createColormap(ctype, colormapC1=colormapC1, colormapC2=colormapC2, colormapC3=colormapC3, colormapC=colormapC)

    if levels is None:
        levels = CPlot.getState('isoScale')
        if levels[0] <= 2: levels[0] = 3

    # kwargs arguments
    extend = kwargs.get('extend', 'neither') # 'neither', 'both', 'min', 'max'
    extendrect = kwargs.get('extendrect', True)
    fontsize = kwargs.get('fontsize', 12)
    labelsize = kwargs.get('labelsize', 10)
    titlepad = kwargs.get('titlepad', 12)
    labelFormat = kwargs.get('labelFormat', '%.2f')
    nticks = kwargs.get('nticks', 5)

    if discrete: # adapt levels[0] if necessary
        while (levels[0]-1)%(nticks-1) != 0: levels[0] += 1

    # Nombre de separation sur la barre
    nlevels = numpy.linspace(levels[1], levels[2], levels[0])
    cticks = numpy.linspace(levels[1], levels[2], nticks)

    if discrete:
        norm = matplotlib.colors.BoundaryNorm(nlevels, cmap.N)
        cset = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    else:
        norm = matplotlib.colors.Normalize(levels[1], levels[2], clip=True)
        cset = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)

    from mpl_toolkits.axes_grid1 import make_axes_locatable
    divider = make_axes_locatable(ax)
    cax = divider.append_axes(location, size=size, pad=pad)
    if location == "top" or location == "bottom": orientation = "horizontal"
    else: orientation = "vertical"
    cbar = fig.colorbar(cset, format=labelFormat, ticks=cticks, cax=cax, orientation=orientation, extendrect=extendrect, extend=extend)

    # Regle les marqueurs de la barre
    cbar.ax.tick_params(which='major', labelsize=labelsize)

    # Titre de la barre
    if title is not None: cbar.ax.set_title(title, fontsize=fontsize, pad=titlepad)

    fig.subplots_adjust(wspace=0.)
    return cbar

#==================================================================
# Read an image file and return it as a numpy array.
#
# IN:
#   fileName (str): image file name
# OUT:
#   img (numpy array): the image
#==================================================================
def getImage(fileName):
    """Read image from file."""
    img = plt.imread(fileName)
    return img

#==================================================================
# Create a subplot with an image in it.
#
# IN:
#   img (str or numpy array): image or image file name
#   figsize (tuple, optional): figure size in inches (default: automatic from image ratio)
#   dpi (float, optional): figure dpi (default: automatic from image size)
#   title (str, optional): subplot title
#   box (boolean): True to draw axes/labels/spines, False to hide the axes
#   xlim (list of 2 floats): x bounds (default: image extent in pixels)
#   ylim (list of 2 floats): y bounds (default: image extent in pixels)
#   **kwargs:
#       fontsize (float, optional): title/label font size (default 12)
#       labelsize (float, optional): tick label size (default 10)
#       interpolation (str, optional): imshow interpolation (default 'none')
#       titlepad (float, optional): title pad (default 12)
#       xlabel (str, optional): x label (default 'x')
#       xlabelpad (float, optional): x label pad (default 11)
#       xticks (list, optional): x ticks (default automatic set by matplotlib)
#       ylabel (str, optional): y label (default 'y')
#       ylabelpad (float, optional): y label pad (default 11)
#       yticks (list, optional): y ticks (default automatic set by matplotlib)
#       boxColor (str, optional): axis spine color (default 'black')
#       boxLineWidth (float, optional): axis spine line width (default 1)
# OUT:
#   fig (matplotlib figure): the figure
#   ax (matplotlib axes): the axes
#==================================================================
def createSubPlot(img='.decorator.png', figsize=None, dpi=None, title=None, box=False, xlim=[], ylim=[], **kwargs):
    """Create a subplot figure."""
    if isinstance(img, str): img = getImage(img)
    sh = img.shape
    winx, winy = sh[1], sh[0]

    # kwargs arguments
    fontsize = kwargs.get('fontsize', 12.)
    labelsize = kwargs.get('labelsize', 10.)
    interpolation = kwargs.get('interpolation', 'none')

    extent = None
    if xlim != [] and ylim != []: extent = xlim+ylim

    if figsize is None:
        figsize = (8, 8*winy/winx) # automatic figsize setting based on image ratio

    if dpi is None:
        dpi = winx/figsize[0] # automatic dpi setting based on the image actual size

    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)

    # apsect = 1: aspect ratio always respected
    ax.imshow(img, animated=True, aspect=1., extent=extent, interpolation=interpolation)
    if extent is not None: ax.set(xlim=xlim, ylim=ylim)

    if box:
        if extent is not None: # xlim and ylim are defined
            xlabel = kwargs.get('xlabel', 'x')
            xlabelpad = kwargs.get('xlabelpad', 11.)
            xticks = kwargs.get('xticks', None)
            ax.set_xlabel(xlabel, fontsize=fontsize, labelpad=xlabelpad)
            if xticks is not None: ax.set_xticks(xticks)

            ylabel = kwargs.get('ylabel', 'y')
            ylabelpad = kwargs.get('ylabelpad', 11.)
            yticks = kwargs.get('yticks', None)
            ax.set_ylabel(ylabel, fontsize=fontsize, labelpad=ylabelpad)
            ax.tick_params(which='major', labelsize=labelsize)
            if yticks is not None: ax.set_yticks(yticks)
        else:
            boxColor = kwargs.get('boxColor', 'black')
            boxLineWidth = kwargs.get('boxLineWidth', 1.)
            ax.set(xticks=[], yticks=[])
            for spine in ax.spines.values():
                spine.set_linewidth(boxLineWidth)
                spine.set_color(boxColor)
    else:
        ax.set_axis_off()

    if title is not None:
        titlepad = kwargs.get('titlepad', 12.)
        ax.set_title(title, fontsize=fontsize, pad=titlepad)

    return fig, ax


#==================================================================
# Create an inset (zoom) in an existing subplot.
#
# IN:
#   fig (matplotlib figure): the figure
#   ax (matplotlib axes): the parent axes
#   img (str or numpy array): image or image file name displayed in the inset
#   xlim (list of 2 floats): x bounds of the zoomed region (default: image extent in pixels)
#   ylim (list of 2 floats): y bounds of the zoomed region (default: image extent in pixels)
#   size (str or float): inset width relative to the parent axes (e.g. '30%')
#   loc (str): inset location ('upper right', 'upper left', 'lower right', 'lower left', 'center', ...)
#   indicateZoom (boolean): True to draw the zoom indication lines
#   adjustSubplot (boolean): True to adjust the parent subplot to entirely display the inset zoom
#   **kwargs:
#       interpolation (str, optional): imshow interpolation (default 'none')
#       insetLineWidth (float, optional): inset spine and zoom (rectangle and indication lines) line width (default 1)
#       insetColor (str, optional): inset spine and zoom color (rectangle and indication lines) (default 'k')
#       bbox_to_anchor (tuple, optional): (x, y, width, height) anchor box in axes units (default (0.05, 0.05, 0.9, 0.9))
#       pad (float, optional): margin used when adjustSubplot is True (default 0.05)
# OUT:
#   ins (matplotlib axes): the inset axes
#==================================================================
def _adjustFigureForInset__(fig, ax, ins, pad=0.01):
    # Required for accurate bbox computations
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    # Get fig info
    dpi = fig.dpi
    w, h = fig.get_size_inches()

    # Inset bbox in figure units
    bboxInset = ins.get_tightbbox(renderer)
    xminInset, xmaxInset = bboxInset.x0/(dpi*w), bboxInset.x1/(dpi*w)
    yminInset, ymaxInset = bboxInset.y0/(dpi*h), bboxInset.y1/(dpi*h)

    # Parent ax bbox in figure units
    bboxParent = ax.get_position()
    xminParent, xmaxParent = bboxParent.x0, bboxParent.x1
    yminParent, ymaxParent = bboxParent.y0, bboxParent.y1

    # Relative positions of the inset within the parent
    overLeft = (xminInset - xminParent)/(xmaxParent - xminParent)
    overRight = (xmaxInset - xminParent)/(xmaxParent - xminParent)
    overBottom = (yminInset - yminParent)/(ymaxParent - yminParent)
    overTop = (ymaxInset - yminParent)/(ymaxParent - yminParent)

    # Initial positions of the subplot
    left, right = xminParent, xmaxParent
    bottom, top = yminParent, ymaxParent

    # Adjust positions with inset
    if xminInset < pad and overLeft < 0:
        left += (pad - xminInset)/(1 - overLeft)
    if xmaxInset > 1 - pad and overRight > 1:
        right -= (xmaxInset - 1 + pad)/overRight
    if yminInset < pad and overBottom < 0:
        bottom += (pad - yminInset)/(1 - overBottom)
    if ymaxInset > 1 - pad and overTop > 1:
        top -= (ymaxInset - 1 + pad)/overTop

    fig.subplots_adjust(left=left, right=right, bottom=bottom, top=top)

    return None

def createInsetPlot(fig, ax, img='.decorator.png', xlim=[], ylim=[], size='30%', loc='upper right', indicateZoom=True, adjustSubplot=True, **kwargs):
    """Create an inset in the active subplot."""
    if isinstance(img, str): img = getImage(img)
    sh = img.shape
    winx, winy = sh[1], sh[0]

    # kwargs arguments
    interpolation = kwargs.get('interpolation', 'none')
    insetLineWidth = kwargs.get('insetLineWidth', 1.)
    insetColor = kwargs.get('insetColor', 'k')
    bbox_to_anchor = kwargs.get('bbox_to_anchor', (0.05, 0.05, 0.9, 0.9)) # (x, y, width, height)
    pad = kwargs.get('pad', 0.05)

    extent = None
    if xlim != [] and ylim != []:
        extent = xlim+ylim
        insetScale = (ylim[1]-ylim[0])/(xlim[1]-xlim[0]) # zoomed region aspect ratio
    else:
        insetScale = winy/winx # image aspect ratio

    # inset axes within the parent axes
    if isinstance(size, str):
        if '%' in size: size = float(size.replace('%', ''))/100.
        else: size = float(size)
    insetWidth = size
    pos = ax.get_position()
    axWidth, axHeight = pos.width, pos.height
    figWidth, figHeight = fig.get_size_inches()
    parentAspect = (axWidth*figWidth)/(axHeight*figHeight)
    insetHeight = size*insetScale*parentAspect
    insetPosition = [0., 0.]

    if 'upper' in loc or 'top' in loc: insetPosition[1] = (bbox_to_anchor[1]+bbox_to_anchor[3])-insetHeight
    elif 'lower' in loc or 'bottom' in loc: insetPosition[1] = bbox_to_anchor[1]
    else: insetPosition[1] = (2*bbox_to_anchor[1]+bbox_to_anchor[3])/2 - insetHeight/2.

    if 'right' in loc: insetPosition[0] = (bbox_to_anchor[0]+bbox_to_anchor[2])-insetWidth
    elif 'left' in loc: insetPosition[0] = bbox_to_anchor[0]
    else: insetPosition[0] = (2*bbox_to_anchor[0]+bbox_to_anchor[2])/2 - insetWidth/2.

    bounds = [insetPosition[0], insetPosition[1], insetWidth, insetHeight]
    ins = ax.inset_axes(bounds)

    # apsect = 1: aspect ratio always respected
    ins.imshow(img, animated=True, aspect=1., extent=extent, interpolation=interpolation)
    if extent is not None: ins.set(xlim=xlim, ylim=ylim)
    ins.set(xticks=[], yticks=[])
    for spine in ins.spines.values():
        spine.set_linewidth(insetLineWidth)
        spine.set_color(insetColor)

    if indicateZoom and extent:
        _, connectors = ax.indicate_inset_zoom(ins, edgecolor=insetColor, linewidth=insetLineWidth, alpha=1.)
        for connector in connectors: connector.set_linewidth(insetLineWidth)

    if adjustSubplot: _adjustFigureForInset__(fig, ax, ins, pad=pad)

    return ins

#==================================================================
# Create a text in an axes (position in axes fraction coordinates).
#
# IN:
#   ax (matplotlib axes): the axes
#   posx (float): x position (axes fraction)
#   posy (float): y position (axes fraction)
#   text (str): the text
#   size (float): font size
#   color (str): text color
#   box (boolean): True to draw a box around the text
#   boxColor (str): box edge color
#   boxBackColor (str): box background color
#   **kwargs: additional ax.text arguments
# OUT:
#   ax (matplotlib axes): the axes
#==================================================================
def createText(ax, posx=0, posy=0, text='', size=20, color="black",
               box=False, boxColor="black", boxBackColor="white", **kwargs):
    """Create text."""
    if not box:
        ax.text(posx, posy, text, size=size, ha='left', va='bottom', color=color, transform=ax.transAxes, **kwargs)
    else:
        ax.text(posx, posy, text, size=size, ha='left', va='bottom', color=color, transform=ax.transAxes,
                bbox=dict(boxstyle="round, pad=0.2, rounding_size=0.02", ec=boxColor, fc=boxBackColor), **kwargs)
    return ax

#==================================================================
# Save the current figure to a file.
#
# IN:
#   fileName (str): output file name
#   dpi (str or float): figure dpi (default 'figure')
#   tightLayout (boolean): True to save a tight bbox of the figure (Warning: modifies the fig size)
#   pad (float): Amount of padding in inches around the figure when tightLayout is True.
# OUT:
#   None
#==================================================================
def savefig(fileName, dpi='figure', tightLayout=False, pad=0.):
    """Save current figure in a file."""
    bbox_inches = None
    if tightLayout: bbox_inches = 'tight'
    print("Write %s"%fileName)
    plt.savefig(fileName, dpi=dpi, bbox_inches=bbox_inches, pad_inches=pad)

#==================================================================
# Show the current figure (interactive matplotlib window).
#==================================================================
def show():
    """Show current figure."""
    plt.show()

#==================================================================
# Close all matplotlib figures.
#==================================================================
def closeAll():
    """Close all figures."""
    plt.close('all')

#==================================================================
# Transform 3D coordinates to image pixel coordinates (written by Luis Bernardos).
#
# IN:
#   points (list): list of 3D points
#   win (list of 2 ints): window size in pixels (width, height)
#   posCam (tuple): camera position
#   posEye (tuple): eye position
#   dirCam (tuple): camera direction
#   viewAngle (float): camera vertical angle of view in degrees
# OUT:
#   pixels (list): list of [px, py] pixel positions
#==================================================================
def xyz2Pixel__(points, win, posCam, posEye, dirCam, viewAngle):
    """Return the two-component image-pixel positions of a set of points located in the 3D world of CPlot."""

    # ------------------------------- #
    # BUILD FRENET UNIT FRAME (b,n,c) #
    # ------------------------------- #
    # <c> is the Camera axes unit vector
    c = numpy.array(posCam) - numpy.array(posEye)
    R = numpy.sqrt(c.dot(c)) # R is distance between posCam and posEye
    c /= R

    # <b> is binormal
    b = numpy.cross(numpy.array(dirCam),c)
    b /= numpy.sqrt(b.dot(b))

    # <n> is normal
    n = numpy.cross(c,b)
    n /= numpy.sqrt(b.dot(b))

    # <h> is the constant total height of the curvilinear window
    va = numpy.deg2rad(viewAngle)
    h = R * va
    h = 2 * R * numpy.tan(va/2.)

    # used to transform curvilinear unit to pixel
    crv2Pixel = float(win[1]) / h

    pixels = []

    # The window plane is defined as a set of three points (p0, p1, p2)
    p0 = numpy.array(posEye)
    p1 = p0+b
    p2 = p0+n
    p01 = p1 - p0 # segment
    p02 = p2 - p0 # segment

    for point in points:
        # ----------------------------------- #
        # COMPUTE pixel-position of point <p> #
        # ----------------------------------- #
        p = numpy.array(point)

        # Shall compute the intersection of the view of point <p> with the window plane

        # Such line is defined through two points (la, lb) as
        la, lb = numpy.array(posCam), p
        lab = lb - la # segment

        # Intersection is given by equation x = la + lab*t
        den = -lab.dot(numpy.cross(p01,p02))

        # Only for information (computation not required):
        # t = numpy.cross(p01,p02).dot(la-p0) / den
        # x = la + lab*t

        # parametric components (u, v) are actually what we look for
        u = numpy.cross(p02,-lab).dot(la-p0) / den
        v = numpy.cross(-lab,p01).dot(la-p0) / den

        # width and height in pixels are expressed in terms of (u, v)
        # Pixel components relative to Figure origin (upper left)
        pxP_w =  u*crv2Pixel + 0.5*float(win[0])
        pxP_h = -v*crv2Pixel + 0.5*float(win[1])

        pixels += [[pxP_w, pxP_h]]
    return pixels

#==================================================================
# Transform 3D coordinates to image pixel coordinates using the current CPlot camera state.
#
# IN:
#   Xs (list): list of 3D points
# OUT:
#   pixels (list): list of [px, py] pixel positions
#==================================================================
def xyz2Pixel(Xs):
    """Transform 3D coordinates in pixel image coordinates for a set of points."""
    posCam = CPlot.getState("posCam")
    posEye = CPlot.getState("posEye")
    dirCam = CPlot.getState("dirCam")
    viewAngle = CPlot.getState("viewAngle")
    win = CPlot.getState("win")
    return xyz2Pixel__(Xs, win, posCam, posEye, dirCam, viewAngle)

#==================================================================
# Draw an arrow between two 3D points projected in the image.
#
# IN:
#   ax (matplotlib axes): the axes
#   X1 (list of 3 floats): arrow start (3D coordinates)
#   X2 (list of 3 floats): arrow end / head (3D coordinates)
#   width (float): arrow width
#   text (str, optional): text displayed at the arrow start
#   textSize (float): text font size
#   shiftText (tuple of 2 floats): text shift (dx, dy) in pixels
#   **kwargs: additional ax.arrow arguments (e.g. color)
# OUT:
#   ax (matplotlib axes): the axes
#==================================================================
def createArrow(ax, X1, X2, width=0.001, text=None, textSize=10, shiftText=(0,0), **kwargs):
    """Draw an arrow on figure."""
    poss = xyz2Pixel([X1,X2])
    pos1x, pos1y = poss[0]; pos2x, pos2y = poss[1]
    ax.arrow(pos1x, pos1y, pos2x-pos1x, pos2y-pos1y, width=width, length_includes_head=True, **kwargs)
    if text is not None:
        sx = shiftText[0]
        sy = shiftText[1]
        if 'color' in kwargs:
            color = kwargs['color']
        else: color = 'black'
        ax.text(pos1x+sx, pos1y+sy, s=text, size=textSize, color=color)
    return ax