function cmap = blueWhiteRed(n)
    % diverging colormap: blue (negative) -> white (zero) -> red (positive),
    % with n entries per half (default 128).
    if nargin < 1
        n = 128;
    end
    ramp = linspace(0, 1, n)';
    blue = [ramp ramp ones(n,1)];
    red = [ones(n,1) flipud(ramp) flipud(ramp)];
    cmap = [blue; red];
end
