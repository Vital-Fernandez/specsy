import numpy as np
from matplotlib import pyplot as plt, gridspec, rc_context, cm, colors, rcParams

try:
  from bokeh.plotting import figure, show, save
  from bokeh.models import ColumnDataSource, Whisker, HoverTool, TeeHead, CDSView, GroupFilter   # (existing)
  from bokeh.models import BoxAnnotation, Span, CustomJS, Div, Range1d, Scatter, Spacer
  from bokeh.layouts import row, column
  from bokeh.resources import CDN
  from lime.plotting.bokeh_plots import update_bokeh_figure
  from lime.plotting.format import theme as lime_theme
  bokeh_check = True
except ImportError:
  bokeh_check = False

try:
    from bokeh.plotting import figure, show, save
    from bokeh.models import ColumnDataSource, Whisker, HoverTool, TeeHead, CDSView, GroupFilter
    bokeh_check = True
except ImportError:
    bokeh_check = False

from lime.plotting.plots import _NO_FIG, save_close_fig_swicth

from specsy.io import SpecSyError
from specsy.tools import linear_regression
from specsy.plotting.format import theme, plot_vars


def extinction_gradient(cHbeta, cHbeta_err, frame, rel_Hbeta=True, fname=None, fig_cfg=None, ax_cfg=None, return_fig=False):

    # Extract the parameters from the log
    norm_label = frame.loc[frame.extinction_idcs == 0].index[0]
    norm_latex = frame.loc[frame.extinction_idcs == 0].latex_label.values[0]
    coeff_label = r'Hβ' if rel_Hbeta else norm_latex
    norm_latex = norm_latex.replace('$', '')

    idcs_lines = frame.loc[~np.isnan(frame.extinction_idcs)].index.to_numpy()
    idcs_valid = (frame.loc[idcs_lines].extinction_idcs < 2).to_numpy()

    x_arr = frame.loc[idcs_lines, 'f_lambda'].to_numpy() - frame.loc[norm_label, 'f_lambda']
    y_arr = np.log10(frame.loc[idcs_lines, 'theo_ratio'].to_numpy()) - np.log10(frame.loc[idcs_lines, 'obs_ratio'].to_numpy())
    y_err = (1 / np.log(10)) * (frame.loc[idcs_lines, 'obs_ratio_err'].to_numpy()/frame.loc[idcs_lines, 'obs_ratio'].to_numpy())

    # Linear fitting
    c_HI, c_HI_err, intercept, intercept_err = linear_regression(x_arr[idcs_valid], y_arr[idcs_valid], y_err[idcs_valid])
    linear_fit = c_HI * x_arr + intercept
    linear_label = f'c({coeff_label})={cHbeta:.3f}±{cHbeta_err:.3f}'

    # Adjust the axis labels to include the reference line
    x_label = r'$f_{\lambda} - ' + f'f_{{{norm_latex}}}$'
    y_label = (fr"$\log\left(\frac{{I_{{\lambda}}}}{{I_{{{norm_latex}}}}}\right)_{{\mathrm{{theo}}}}"
               fr"-\log\left(\frac{{F_{{\lambda}}}}{{F_{{{norm_latex}}}}}\right)_{{\mathrm{{obs}}}}$")
    title = fr'c({coeff_label}) extinction calculation'

    if theme.default_lib == 'matplotlib':

        # User configuration overrites user
        PLOT_CONF = theme.fig_defaults()
        AXES_CONF = {'xlabel': x_label, 'ylabel': y_label, 'title': title}

        # Draw the figure
        with rc_context(PLOT_CONF):

            fig, ax = plt.subplots()
            AXES_CONF = AXES_CONF
            ax.set(**AXES_CONF)

            # Plot valid entries
            ax.errorbar(x_arr, y_arr, y_err, fmt='o')

            # Plot excluded entries
            if not np.all(idcs_valid):
                ax.errorbar(x_arr[~idcs_valid], y_arr[~idcs_valid], y_err[~idcs_valid], fmt='o', color='tab:red',
                            label='excluded lines')

            ax.plot(x_arr, linear_fit, linestyle='--', label=linear_label)

            # Labels for the lines
            for i, line_label in enumerate(frame.loc[idcs_lines].index):
                ax.annotate(frame.loc[line_label].latex_label,
                            xy=(x_arr[i], y_arr[i]), xytext=(x_arr[i], y_arr[i] + 1.25 * y_err[i]),
                            horizontalalignment="center", rotation=90,
                            xycoords='data', textcoords=("data", "data"))

            # Legend
            ax.legend(loc=8, ncol=2)

            # Display/save the figure
            save_close_fig_swicth(fname, 'tight', fig_obj=fig)

    elif theme.default_lib == 'bokeh':

        if bokeh_check:

            PLT_CONF = theme.fig_defaults(fig_cfg, plot_lib='bokeh')
            fig = figure(tools=PLT_CONF.get('tools', "pan,wheel_zoom,box_zoom,reset,save"))

            # Valid data set
            source_1 = ColumnDataSource(data=dict(x=x_arr[idcs_valid], y=y_arr[idcs_valid], label=idcs_lines[idcs_valid],
                                        y_upper=y_arr[idcs_valid]+y_err[idcs_valid], y_lower=y_arr[idcs_valid]-y_err[idcs_valid]))
            r1 = fig.scatter('x', 'y', size=8, source=source_1)
            fig.add_layout(Whisker(base="x", upper="y_upper", lower="y_lower", source=source_1, line_color=theme.colors['fg'],
                                   upper_head=TeeHead(size=10, line_color=theme.colors['fg']),
                                   lower_head=TeeHead(size=10, line_color=theme.colors['fg'])))

            if not np.all(idcs_valid):
                source_2 = ColumnDataSource(data=dict(x=x_arr[~idcs_valid], y=y_arr[~idcs_valid], label=idcs_lines[~idcs_valid],
                                            y_upper=y_arr[~idcs_valid]+y_err[~idcs_valid], y_lower=y_arr[~idcs_valid]-y_err[~idcs_valid]))
                r2 = fig.scatter('x', 'y', size=8, source=source_2,  legend_label='Excluded lines', color='red')
                fig.add_layout(Whisker(base="x", upper="y_upper", lower="y_lower", source=source_2, line_color=theme.colors['fg'],
                                       upper_head=TeeHead(size=10, line_color=theme.colors['fg']),
                                       lower_head=TeeHead(size=10, line_color=theme.colors['fg'])))
                renderers = [r1, r2]
            else:
                renderers = [r1]

            # Hover tool for all points
            fig.add_tools(HoverTool(renderers=renderers, tooltips=[("Label", "@label")]))

            # Linear fit
            fig.line(x_arr, linear_fit, line_dash='dashed', line_width=2, legend_label=linear_label.replace('$', '$$'),
                     color=theme.colors['regression'])

            fig.legend.location = "bottom_center"
            fig.legend.orientation = "horizontal"

            # Plot labels
            fig.xaxis.axis_label = x_label.replace("$", "$$")
            fig.yaxis.axis_label = y_label.replace("$", "$$")

            # # Adjust the format of the plot TODO fix this one
            # update_bokeh_figure(fig, PLT_CONF)

            # Save or display the plot
            if return_fig:
                return fig

            elif fname is not None:
                save(fname, filename=fname)

            else:
                # output_notebook()
                show(fig)

        else:
            raise SpecSyError(f'Please install Bokeh or use "plot" (matplotlib) as the default library"')

    else:
        raise SpecSyError(f'Default plotting library: {theme.default_lib} is not recognized please use "plot" or "bokeh"')

    return
