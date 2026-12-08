function cb = plotGDiff(dG, z_cords, r_grid, r_vals, dmax, fontScale)
    % heatmap of a concentration difference dG = G - G_baseline. Same
    % styling as plotG, but with a diverging colormap and symmetric
    % limits [-dmax, dmax] so that white means no change. NaN entries
    % (no data, e.g. inside a catheter) show as light gray, not white.
    if nargin < 6
        fontScale = 1.0;
    end
    cb = plotG(dG, z_cords, r_grid, r_vals, fontScale);
    colormap(gca, blueWhiteRed)
    caxis([-dmax dmax]);
    set(gca, 'Color', [0.85 0.85 0.85]);
    ylabel(cb, 'G - G_{baseline}', 'FontSize', 18*fontScale)
end
