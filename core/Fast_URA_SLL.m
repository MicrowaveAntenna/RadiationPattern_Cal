function [sll_dB, radiation_dB, u, v, info] = Fast_URA_SLL(Mag, d, n, du, flag)
%FAST_URA_SLL Fast SLL calculation for a rectangular planar array.
% ww = taylorwin(16,4,-25);Mag= ww.*ww.';d=0.5;
% tic;[sll_dB, radiation_dB, u, v, info] = Fast_URA_SLL(Mag, d);toc;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   [sll_dB, radiation_dB, u, v, info] = Fast_URA_SLL(Mag, d)
%   calculates the maximum sidelobe level of a rectangular array with
%   element spacing d normalized to wavelength. Mag is the complex
%   excitation matrix. The array broadside is along the x-axis, and the
%   aperture is placed in the y-z plane.
%
%   Optional inputs:
%       n    : element pattern exponent for cos(theta)^n. Default is 1.
%       du   : u-v sampling interval. Default is 0.005.
%       flag : if true, plot the normalized pattern in the u-v plane.
%
%   Outputs:
%       sll_dB       : peak sidelobe level relative to the main beam (dB).
%       radiation_dB : normalized power pattern in dB over the u-v grid.
%       u, v         : direction-cosine grid vectors.
%       info         : diagnostic information.
%
%   Examples:
%       % Default calculation with cos(theta) element pattern
%       [sll_dB, AF, u, v, info] = Fast_URA_SLL(Mag, d);
%
%       % Use a cos(theta)^2 element pattern
%       [sll_dB, AF, u, v, info] = Fast_URA_SLL(Mag, d, 2);
%
%       % Use a coarser u-v grid for faster optimization
%       [sll_dB, AF, u, v, info] = Fast_URA_SLL(Mag, d, 1, 0.01);
%
%       % Plot the normalized u-v pattern
%       [sll_dB, AF, u, v, info] = Fast_URA_SLL(Mag, d, 1, 0.005, true);
%
%   The direction cosines u and v correspond to the y- and z-directions,
%   respectively. The visible region satisfies u^2 + v^2 <= 1.

    if nargin < 3 || isempty(n)
        n = 1;
    end
    if nargin < 4 || isempty(du)
        du = 0.005;
    end
    if nargin < 5 || isempty(flag)
        flag = false;
    end

    if d <= 0
        error('The normalized element spacing d must be positive.');
    end

    Mag = double(Mag);
    [numY, numZ] = size(Mag);

    u = -1:du:1;
    v = -1:du:1;

    y = ((1:numY) - (numY + 1) / 2).';
    z = ((1:numZ) - (numZ + 1) / 2).';

    k = 2 * pi * d;

    Ey = exp(1j * k * y * u);
    Ez = exp(1j * k * z * v);

    AF = Ey.' * Mag * Ez;

    [UU, VV] = ndgrid(u, v);
    visibleMask = (UU.^2 + VV.^2) <= 1;

    cosTheta = sqrt(max(0, 1 - UU.^2 - VV.^2));
    elemField = cosTheta .^ n;

    fieldMag = abs(AF) .* elemField;
    fieldMag(~visibleMask) = 0;

    maxField = max(fieldMag(:));
    if maxField <= 0
        sll_dB = NaN;
        radiation_dB = -Inf(size(fieldMag));
        info = struct( ...
            'mainLobe_dB', NaN, ...
            'sidelobeAbs_dB', NaN, ...
            'mainIndex', [NaN, NaN], ...
            'sidelobeIndex', [NaN, NaN], ...
            'du', du, ...
            'elementPower', n);
        return;
    end

    % Use the un-clamped dB pattern for peak finding so that the -80 dB
    % floor clamp (applied only for plotting) does not create spurious
    % "peaks" on the visible-region boundary.
    radiation_dB_full = 20 * log10(fieldMag / maxField + realmin);
    radiation_dB_full(~visibleMask) = -Inf;

    % Build the output (clamped) pattern for plotting / return value.
    radiation_dB = radiation_dB_full;
    radiation_dB(visibleMask & radiation_dB < -80) = -80;

    % Find regional maxima: a sample is a peak if it is >= all of its 8
    % neighbors AND strictly > at least one of them.  Strict ">" alone is
    % wrong: when the excitation matrix is symmetric (Mag = Mag.') the AF
    % becomes y/z-swap symmetric, so the diagonal-symmetric peak pair at
    % (u0,v0) and (v0,u0) have IDENTICAL values and are 3x3 diagonal
    % neighbors of each other.  Strict ">" then rejects BOTH of them and
    % the function silently returns a lower (wrong) sidelobe.  The
    % "geMask AND any-strict gtMask" rule below catches such tied peaks
    % while still excluding the flat -80/-Inf background.
    peakMask = localMax2D(radiation_dB_full);
    peakVals = radiation_dB_full(peakMask);
    peakIdx = find(peakMask);

    [peakValsSorted, order] = sort(peakVals, 'descend');
    peakIdxSorted = peakIdx(order);

    if numel(peakValsSorted) >= 2
        mainAbs_dB = peakValsSorted(1);
        sidelobeAbs_dB = peakValsSorted(2);
        sll_dB = sidelobeAbs_dB - mainAbs_dB;
        mainLinIdx = peakIdxSorted(1);
        sidelobeLinIdx = peakIdxSorted(2);
    else
        mainAbs_dB = 0;
        sidelobeAbs_dB = NaN;
        sll_dB = NaN;
        [~, mainLinIdx] = max(radiation_dB(:));
        sidelobeLinIdx = NaN;
    end

    [mainI, mainJ] = ind2sub(size(radiation_dB), mainLinIdx);
    if isnan(sidelobeLinIdx)
        sideI = NaN;
        sideJ = NaN;
    else
        [sideI, sideJ] = ind2sub(size(radiation_dB), sidelobeLinIdx);
    end

    info = struct( ...
        'mainLobe_dB', mainAbs_dB, ...
        'sidelobeAbs_dB', sidelobeAbs_dB, ...
        'mainIndex', [mainI, mainJ], ...
        'sidelobeIndex', [sideI, sideJ], ...
        'mainUV', [u(mainI), v(mainJ)], ...
        'sidelobeUV', [safePick(u, sideI), safePick(v, sideJ)], ...
        'du', du, ...
        'elementPower', n);

    if flag
        figure;
        imagesc(v, u, radiation_dB);
        axis image;
        set(gca, 'YDir', 'normal');
        xlabel('v');
        ylabel('u');
        title(sprintf('Normalized pattern, peak SLL = %.2f dB', sll_dB));
        colormap jet;
        colorbar;
        caxis([-50, 0]);
    end
end

function peakMask = localMax2D(A)
    % Regional-maximum detector for the 3x3 neighborhood.  A point is
    % considered a peak when it is >= every neighbor AND strictly > at
    % least one neighbor.  This correctly handles tied plateau peaks
    % (e.g. the diagonal-symmetric pair (u0,v0)/(v0,u0) of a y/z-symmetric
    % aperture, which are 3x3 diagonal neighbors and bit-exact equal)
    % while still rejecting genuinely flat regions such as the -Inf
    % invisible region or any clamped floor.
    A(~isfinite(A)) = -Inf;

    Apad = -Inf(size(A, 1) + 2, size(A, 2) + 2);
    Apad(2:end-1, 2:end-1) = A;

    geMask = true(size(A));
    gtMask = false(size(A));

    for di = -1:1
        for dj = -1:1
            if di == 0 && dj == 0
                continue;
            end
            neighbor = Apad((2:end-1) + di, (2:end-1) + dj);
            geMask = geMask & (A >= neighbor);
            gtMask = gtMask | (A > neighbor);
        end
    end

    peakMask = geMask & gtMask & isfinite(A);
end

function val = safePick(vec, idx)
    if isnan(idx)
        val = NaN;
    else
        val = vec(idx);
    end
end
