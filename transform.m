function [xformed_image, theta] = transform(fixed_pts, moving_pts, moving_image, fixed_image)
%TRANSFORM Estimate and apply 2D similarity transform manually.
%
% [xformed_image, theta] = transform(fixed_pts, moving_pts, moving_image, fixed_image)
% fixed_pts  : N-by-2 points [x_i, y_i] in fixed image
% moving_pts : N-by-2 points [u_i, v_i] in moving image
% moving_image : grayscale moving image
% fixed_image  : grayscale fixed image (defines output size/grid). Optional.
%
% theta = [a; b; tx; ty], with:
%   a = s*cos(phi), b = s*sin(phi)
% Similarity model:
%   x_i = a*u_i - b*v_i + tx
%   y_i = b*u_i + a*v_i + ty
%
% The transformation is implemented using inverse mapping and bilinear
% interpolation (no geometric transform toolbox functions).

    validateattributes(fixed_pts, {'numeric'}, {'2d', 'ncols', 2, 'nonempty'}, ...
        mfilename, 'fixed_pts', 1);
    validateattributes(moving_pts, {'numeric'}, {'2d', 'ncols', 2, 'nonempty'}, ...
        mfilename, 'moving_pts', 2);
    if size(fixed_pts, 1) ~= size(moving_pts, 1)
        error('fixed_pts and moving_pts must contain the same number of points.');
    end
    if size(fixed_pts, 1) < 2
        error('At least two correspondences are required.');
    end
    if ndims(moving_image) ~= 2
        error('This implementation expects a grayscale moving image.');
    end
    if nargin < 4 || isempty(fixed_image)
        fixed_image = moving_image;
    end
    if ndims(fixed_image) ~= 2
        error('This implementation expects a grayscale fixed image.');
    end

    fixed_pts = double(fixed_pts);
    moving_pts = double(moving_pts);

    n = size(fixed_pts, 1);
    X = zeros(2 * n, 4);
    f = zeros(2 * n, 1);

    % For each correspondence i:
    %   f_i = [x_i; y_i]
    %   theta = [a; b; tx; ty]
    %   X_i = [u_i, -v_i, 1, 0;
    %          v_i,  u_i, 0, 1]
    % Stacking all (X_i, f_i) gives X*theta = f.
    for i = 1:n
        u_i = moving_pts(i, 1);
        v_i = moving_pts(i, 2);
        x_i = fixed_pts(i, 1);
        y_i = fixed_pts(i, 2);

        X(2 * i - 1, :) = [u_i, -v_i, 1, 0];
        X(2 * i,     :) = [v_i,  u_i, 0, 1];
        f(2 * i - 1) = x_i;
        f(2 * i)     = y_i;
    end

    % Least-squares solution:
    % theta_hat = argmin ||X*theta - f||_2^2
    % MATLAB backslash solves this directly in a numerically stable way.
    theta = X \ f;

    a = theta(1);
    b = theta(2);
    tx = theta(3);
    ty = theta(4);

    [h_mov, w_mov] = size(moving_image);
    [h_fix, w_fix] = size(fixed_image);
    I = double(moving_image);
    out = zeros(h_fix, w_fix);
    valid_mask = false(h_fix, w_fix);

    gray_fill = get_gray_fill(class(moving_image));

    denom = a^2 + b^2;
    if denom < 1e-12
        error('Degenerate transform: estimated scale is too small.');
    end

    % Loop over fixed-image pixel coordinates directly.
    for y_out = 1:h_fix
        for x_out = 1:w_fix
            % Inverse mapping from output/fixed coordinates to moving image:
            % [u; v] = (1/(a^2+b^2)) * [ a  b; -b  a ] * ([x; y] - [tx; ty])
            dx = x_out - tx;
            dy = y_out - ty;
            u = ( a * dx + b * dy) / denom;
            v = (-b * dx + a * dy) / denom;

            if u < 1 || u > w_mov || v < 1 || v > h_mov
                out(y_out, x_out) = 0; % invalid -> black background
                continue;
            end

            u0 = floor(u);
            v0 = floor(v);
            u1 = u0 + 1;
            v1 = v0 + 1;

            if u1 > w_mov || v1 > h_mov || u0 < 1 || v0 < 1
                out(y_out, x_out) = 0; % invalid -> black background
                continue;
            end

            du = u - u0;
            dv = v - v0;

            % Bilinear interpolation weights:
            % I(u,v) = (1-du)(1-dv)I(u0,v0) + du(1-dv)I(u1,v0)
            %        + (1-du)dv I(u0,v1) + du dv I(u1,v1)
            I00 = I(v0, u0);
            I10 = I(v0, u1);
            I01 = I(v1, u0);
            I11 = I(v1, u1);

            out(y_out, x_out) = ...
                (1 - du) * (1 - dv) * I00 + ...
                 du      * (1 - dv) * I10 + ...
                (1 - du) * dv       * I01 + ...
                 du      * dv       * I11;
            valid_mask(y_out, x_out) = true;
        end
    end

    % Crop to the bounding box of valid mapped pixels to remove wedges/borders.
    [valid_rows, valid_cols] = find(valid_mask);
    if ~isempty(valid_rows)
        rmin = min(valid_rows);
        rmax = max(valid_rows);
        cmin = min(valid_cols);
        cmax = max(valid_cols);
        out = out(rmin:rmax, cmin:cmax);
    end

    xformed_image = cast_to_input_class(out, class(moving_image));
end

function g = get_gray_fill(img_class)
    if startsWith(img_class, 'uint')
        g = double(intmax(img_class)) / 2;
    elseif startsWith(img_class, 'int')
        g = 0;
    else
        g = 0.5;
    end
end

function out = cast_to_input_class(in, img_class)
    switch img_class
        case {'uint8', 'uint16', 'uint32', 'uint64', 'int8', 'int16', 'int32', 'int64'}
            out = cast(round(in), img_class);
        otherwise
            out = cast(in, img_class);
    end
end
