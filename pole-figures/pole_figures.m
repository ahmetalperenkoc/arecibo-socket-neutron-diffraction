clear; close all; clc;
% Fig. S4: {211} and {220} pole figures of the d0 cut wire piece (runs 4382 and
% 4381). MTEX computes an ODF from each pole figure and plots the recalculated
% pole figure. Requires MTEX (https://mtex-toolbox.github.io) on the MATLAB path.
% Style of the published Fig. S4: parula colour map (as in Fig. 2), smooth filled
% contours (100 levels), Arial 7 pt, bold title and Min/Max labels, thin outer
% circle, one colour bar per pole figure labelled MRD (multiples of a random
% distribution).
% Output (this folder): FigS4_pole_figure_211.pdf/.png and FigS4_pole_figure_220.pdf/.png

script_dir = fileparts(mfilename('fullpath'));
data = readtable(fullfile(script_dir, 'texture_data.csv'), 'TextType', 'string');

setMTEXpref('pfAnnotations', @(varargin) []);
setMTEXpref('defaultColorMap', parula);
setMTEXpref('FontSize', 7);
crystal_symmetry = crystalSymmetry( ...
    'm-3m', [2.866, 2.866, 2.866], 'mineral', 'Iron alpha');
specimen_symmetry = specimenSymmetry('triclinic');

make_pole_figure(data, "{211}", Miller({2, 1, 1}, crystal_symmetry), ...
    crystal_symmetry, specimen_symmetry, '(211)', ...
    fullfile(script_dir, 'FigS4_pole_figure_211'));
make_pole_figure(data, "{220}", Miller({2, 2, 0}, crystal_symmetry), ...
    crystal_symmetry, specimen_symmetry, '(220)', ...
    fullfile(script_dir, 'FigS4_pole_figure_220'));


function make_pole_figure(data, reflection, miller_index, crystal_symmetry, ...
        specimen_symmetry, plane_label, file_stem)
    selected = data(data.reflection == reflection, :);
    direction = vector3d( ...
        'polar', selected.chi_deg * degree, selected.phi_deg * degree);
    pole_figure = PoleFigure( ...
        miller_index, direction, selected.intensity, ...
        'CS', crystal_symmetry, 'SS', specimen_symmetry);
    orientation_distribution = calcODF(pole_figure, 'silent');
    fit_error = calcError(orientation_distribution, pole_figure);
    fprintf('%s pole-figure fit error: %.8g\n', reflection, fit_error);

    % 100 contour levels between the minimum and maximum of the recalculated
    % pole figure
    pdf_values = calcPDF(orientation_distribution, pole_figure.h, ...
        equispacedS2Grid('resolution', 1 * degree, 'upper'));
    levels = linspace(min(pdf_values), max(pdf_values), 100);

    figure('Color', 'w');
    plotPDF(orientation_distribution, pole_figure.h, 'contourf', levels, ...
        'minmax', 'noTitle');
    set(findobj(gcf, 'Type', 'contour'), 'LineStyle', 'none');   % smooth fill
    set(findobj(gcf, 'Type', 'line'), 'LineWidth', 0.5);         % outer circle
    annotations = findall(gcf, 'Type', 'text');
    for k = 1:numel(annotations)                                 % Min:/Max: labels
        if any(contains(string(annotations(k).String), ["Min", "Max"]))
            set(annotations(k), 'Interpreter', 'tex', 'FontName', 'Arial', ...
                'FontWeight', 'bold');
        end
    end
    pole_axes = gca;
    title(pole_axes, [plane_label ' ' char(945) '-Fe'], 'Interpreter', 'none', ...
        'FontName', 'Arial', 'FontWeight', 'bold', 'FontSize', 7);
    pole_axes.Title.Visible = 'on';
    mtexColorbar;
    colour_bar = findall(gcf, 'Type', 'colorbar');
    set(colour_bar, 'FontName', 'Arial', 'FontSize', 7);
    colour_bar.Title.String = 'MRD';
    set(colour_bar.Title, 'FontName', 'Arial', 'FontWeight', 'normal', 'FontSize', 7);
    set(gcf, 'Units', 'inches', 'Position', [1, 1, 3.75, 3.6]);
    exportgraphics(gcf, [file_stem '.pdf'], 'ContentType', 'vector');
    exportgraphics(gcf, [file_stem '.png'], 'Resolution', 300);
end
