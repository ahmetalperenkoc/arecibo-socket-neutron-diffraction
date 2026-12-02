close all; clear; clc;
% Fig. 3B (M8N, wires A-C) and Fig. 3D (B12W, wires D-F): axial residual strain
% along the embedded wires, error bars +-1 standard deviation.
% Style of the published Fig. 3: Arial, 8 pt axes text, wire colours #CC79A7,
% #D55E00 and #0072B2, filled diamonds on 1 pt lines, 0.5 pt error bars, and
% the same mm scale in both panels, true minus signs.
% Output (this folder): Fig3B_M8N.pdf/.png and Fig3D_B12W.pdf/.png

script_dir = fileparts(mfilename('fullpath'));
data = readtable(fullfile(script_dir, 'fitted_values.csv'), 'TextType', 'string');

colors = [
    204, 121, 167;   % wires A and D
    213,  94,   0;   % wires B and E
      0, 114, 178    % wires C and F
] / 255;

plot_specimen(data, "M8N", ["Wire A", "Wire B", "Wire C"], colors, ...
    [-5, 120], 1.83, 'southeast', fullfile(script_dir, 'Fig3B_M8N'));
plot_specimen(data, "B12W", ["Wire D", "Wire E", "Wire F"], colors, ...
    [-5, 200], 2.99, 'northeast', fullfile(script_dir, 'Fig3D_B12W'));


function plot_specimen(data, specimen, wires, colors, x_limits, ...
        axes_width, legend_location, file_stem)
    % Axes sizes in inches, as in the published panels (1.67 in tall).
    axes_height = 1.67;
    margins = [0.62, 0.48, 0.12, 0.08];   % left, bottom, right, top
    figure_size = [margins(1) + axes_width + margins(3), ...
                   margins(2) + axes_height + margins(4)];
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1, 1, figure_size]);
    ax = axes(fig, 'Units', 'inches', ...
        'Position', [margins(1), margins(2), axes_width, axes_height]);
    hold(ax, 'on');

    line_handles = gobjects(1, numel(wires));
    for index = 1:numel(wires)
        selected = data.specimen == specimen & data.wire == wires(index);
        wire_data = sortrows(data(selected, :), 'plot_order');

        d = wire_data.d_spacing_angstrom;
        d_uncertainty = wire_data.d_spacing_uncertainty_angstrom;
        d0 = wire_data.d0_angstrom;
        d0_uncertainty = wire_data.d0_uncertainty_angstrom;
        strain = (d - d0) ./ d0 * 1e6;
        strain_uncertainty = sqrt( ...
            (d_uncertainty ./ d0).^2 + ...
            (d .* d0_uncertainty ./ d0.^2).^2) * 1e6;

        errorbar(ax, wire_data.measurement_position_mm, strain, strain_uncertainty, ...
            'LineStyle', 'none', 'LineWidth', 0.5, 'CapSize', 6, ...
            'Color', colors(index, :), 'HandleVisibility', 'off');
        line_handles(index) = plot(ax, wire_data.measurement_position_mm, strain, ...
            'd-', 'LineWidth', 1, 'MarkerSize', 3, 'Color', colors(index, :), ...
            'MarkerEdgeColor', colors(index, :), 'MarkerFaceColor', colors(index, :));
    end

    set(ax, 'FontName', 'Arial', 'FontSize', 8, 'TickDir', 'out', ...
        'Box', 'off', 'LineWidth', 0.5);
    xlabel(ax, 'Distance from the tip of the wire (mm)');
    ylabel(ax, ['Axial residual strain (' char(956) char(949) ')'], 'Interpreter', 'none');
    legend(ax, line_handles, cellstr(wires), 'Location', legend_location, 'Box', 'off', ...
        'FontName', 'Arial');
    xlim(ax, x_limits);
    ylim(ax, [-1000, 1000]);
    xticks(ax, 0:20:x_limits(2));
    yticks(ax, -1000:250:1000);
    yticklabels(ax, strrep(string(-1000:250:1000), '-', char(8722)));   % true minus

    exportgraphics(fig, [file_stem '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [file_stem '.png'], 'Resolution', 300);
end
