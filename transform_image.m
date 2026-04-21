function [xformed_image, theta] = transform_image(fixed_pts, moving_pts, moving_image)
%TRANSFORM_IMAGE Similarity registration using least squares and inverse warping.
%   [xformed_image, theta] = transform_image(fixed_pts, moving_pts, moving_image)
%   estimates the similarity transform that maps moving_pts to fixed_pts.
%
%   Model:
%       x = a*u - b*v + tx
%       y = b*u + a*v + ty
%   where [u, v] are moving points and [x, y] are fixed points.
%
%   theta = [a; b; tx; ty], where:
%       a = s*cos(phi), b = s*sin(phi)
%
%   The output image has the same size as moving_image. Pixels outside the
%   moving image support are filled with mid-gray.

    validateattributes(fixed_pts, {'numeric'}, {'2d', 'ncols', 2, 'nonempty'}, mfilename, 'fixed_pts', 1);
    validateattributes(moving_pts, {'numeric'}, {'2d', 'ncols', 2, 'nonempty'}, mfilename, 'moving_pts', 2);
    if size(fixed_pts, 1) ~= size(moving_pts, 1)
        error('fixed_pts and moving_pts must have the same number of rows.');
    end
    if size(fixed_pts, 1) < 2
        error('At least two point pairs are required.');
    end

    fixed_pts = double(fixed_pts);
    moving_pts = double(moving_pts);

    n = size(fixed_pts, 1);
    X = zeros(2 * n, 4);
    f = zeros(2 * n, 1);

    for i = 1:n
        u = moving_pts(i, 1);
        v = moving_pts(i, 2);
        x = fixed_pts(i, 1);
        y = fixed_pts(i, 2);

        X(2 * i - 1, :) = [u, -v, 1, 0];
        X(2 * i,     :) = [v,  u, 0, 1];
        f(2 * i - 1) = x;
        f(2 * i)     = y;
    end

    theta = (X' * X) \ (X' * f);
    a = theta(1);
    b = theta(2);
    tx = theta(3);
    ty = theta(4);

    [h, w] = size(moving_image);
    in_class = class(moving_image);
    I = double(moving_image);

    denom = a^2 + b^2;
    if denom < 1e-12
        error('Estimated transform is degenerate (scale too close to zero).');
    end

    [Xq, Yq] = meshgrid(1:w, 1:h);
    Xq = Xq(:);
    Yq = Yq(:);

    % Inverse map from fixed-space pixel to moving-space coordinates.
    dx = Xq - tx;
    dy = Yq - ty;
    U = ( a * dx + b * dy) / denom;
    V = (-b * dx + a * dy) / denom;

    % Bilinear interpolation.
    u0 = floor(U); u1 = u0 + 1;
    v0 = floor(V); v1 = v0 + 1;

    valid = u0 >= 1 & u1 <= w & v0 >= 1 & v1 <= h;

    out = ones(h * w, 1) * get_gray_fill(in_class);
    if any(valid)
        idx = find(valid);

        u0v = u0(idx); u1v = u1(idx);
        v0v = v0(idx); v1v = v1(idx);
        Uv = U(idx); Vv = V(idx);

        wa = (u1v - Uv) .* (v1v - Vv); % (u0, v0)
        wb = (Uv - u0v) .* (v1v - Vv); % (u1, v0)
        wc = (u1v - Uv) .* (Vv - v0v); % (u0, v1)
        wd = (Uv - u0v) .* (Vv - v0v); % (u1, v1)

        Ia = I(sub2ind([h, w], v0v, u0v));
        Ib = I(sub2ind([h, w], v0v, u1v));
        Ic = I(sub2ind([h, w], v1v, u0v));
        Id = I(sub2ind([h, w], v1v, u1v));

        out(idx) = wa .* Ia + wb .* Ib + wc .* Ic + wd .* Id;
    end

    xformed_image = reshape(out, [h, w]);
    xformed_image = cast_to_input_class(xformed_image, in_class);
end

function g = get_gray_fill(in_class)
    if startsWith(in_class, 'uint')
        g = double(intmax(in_class)) / 2;
    elseif startsWith(in_class, 'int')
        g = 0;
    else
        g = 0.5;
    end
end

function out = cast_to_input_class(in, in_class)
    switch in_class
        case {'uint8', 'uint16', 'uint32', 'uint64', 'int8', 'int16', 'int32', 'int64'}
            out = cast(round(in), in_class);
        otherwise
            out = cast(in, in_class);
    end
end
