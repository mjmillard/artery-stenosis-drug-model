function axs = plotGPanels(plotPanel, n_panels, titles, cbLabel)
    % 1 x n_panels row of heatmaps sharing one color scale, for the grouped
    % sweep figures. plotPanel(i) draws panel i into the current axes and
    % returns its colorbar (as plotG / plotGDiff do); per-panel colorbars
    % are replaced by a single shared one, and the r-axis label is kept on
    % the first panel only, so panels do not collide at full font size.
    % Returns the panel axes for any per-script adjustments.
    tiledlayout(1, n_panels, 'TileSpacing', 'compact', 'Padding', 'compact');
    axs = gobjects(1, n_panels);
    for i = 1:n_panels
        axs(i) = nexttile;
        delete(plotPanel(i));
        title(titles{i}, 'FontSize', 18);
        if i > 1
            ylabel('');
        end
    end
    cb = colorbar;
    cb.Layout.Tile = 'east';
    set(cb, 'FontSize', 16);
    ylabel(cb, cbLabel, 'FontSize', 18)
end
