function D_dBi = DirectivityFromUV(radiation_dB, u, v)
%DIRECTIVITYFROMUV Calculate directivity in dBi from a normalized u-v pattern.
%   D_dBi = DirectivityFromUV(radiation_dB, u, v) calculates the directivity
%   from radiation_dB returned by Fast_URA_SLL. radiation_dB is assumed to be
%   a normalized field pattern in dB, i.e., 20*log10(|E|/max(|E|)).

    if nargin ~= 3
        error('DirectivityFromUV requires radiation_dB, u, and v.');
    end

    if numel(u) < 2 || numel(v) < 2
        error('u and v must contain at least two samples.');
    end

    if ~isequal(size(radiation_dB), [numel(u), numel(v)])
        error('size(radiation_dB) must be [numel(u), numel(v)].');
    end

    [UU, VV] = ndgrid(u, v);
    cosTheta = sqrt(max(0, 1 - UU.^2 - VV.^2));

    visibleMask = (UU.^2 + VV.^2 < 1) & isfinite(radiation_dB) & cosTheta > 0;

    powerPattern = 10.^(radiation_dB / 10);

    du = mean(diff(u));
    dv = mean(diff(v));

    radiatedPowerNorm = sum(powerPattern(visibleMask) ./ cosTheta(visibleMask), 'all') * abs(du * dv);

    if radiatedPowerNorm <= 0 || ~isfinite(radiatedPowerNorm)
        D_dBi = NaN;
        return;
    end

    D = 4 * pi / radiatedPowerNorm;
    D_dBi = 10 * log10(D);
end
