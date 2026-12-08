function [cb, im] = plotG(sol, z_cords, r_grid, r_vals, fontScale, wallWidth)
    % shared heatmap styling for G(r,z) solutions, in physical (z,r)
    % coordinates, with the arterial wall R(z) (r_vals) drawn in black.
    % NaN entries are transparent. fontScale compensates figures rendered
    % at a smaller page-width fraction (e.g. Fig 3's side-by-side panels)
    % so on-page text size stays consistent. wallWidth (default 2) is the
    % R(z) line width.
    if nargin < 5 || isempty(fontScale)
        fontScale = 1.0;
    end
    if nargin < 6 || isempty(wallWidth)
        wallWidth = 2;
    end
    tickFont = 16*fontScale;
    labelFont = 18*fontScale;

    im = imagesc(z_cords, r_grid, sol);
    set(im, 'AlphaData', ~isnan(sol));
    set(gca, 'YDir', 'normal', 'FontSize', tickFont);
    colormap(gca, jet)
    caxis([0 0.5]);
    cb = colorbar;
    set(cb, 'FontSize', tickFont);
    ylabel(cb, 'G Value', 'FontSize', labelFont)
    ylabel('r-axis', 'FontSize', labelFont)
    xlabel('z-axis', 'FontSize', labelFont)
    xticks([0 0.5 1 1.5 2])
    xticklabels({'0', '0.5', '1.0', '1.5', '2.0'})
    yticks(linspace(r_grid(1), 1, 10))
    yticklabels(arrayfun(@(v) sprintf('%.2f', v), linspace(r_grid(1), 1, 10), 'UniformOutput', false))

    hold on
    plot(z_cords, r_vals, 'k', 'LineWidth', wallWidth);
    hold off
end
