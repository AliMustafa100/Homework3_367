function results = solve_problem1()
%SOLVE_PROBLEM1 Solve registration task for Homework 3 (Problem 1).
% Returns a struct with transformation parameters and RMSE.

    fixed_img = imread('BrainProtonDensitySliceBorder20.png');
    moving_img = imread('BrainProtonDensitySliceR10X13Y17.png');

    fixed_pts = [
         86,  99;
        136, 101;
         96, 159;
        125, 154;
         48, 128;
        177, 134;
        169,  89;
        161,  84;
        144,  58;
         60,  81
    ];

    moving_pts = [
        106, 112;
        153, 121;
        104, 172;
        134, 172;
         62, 133;
        188, 161;
        187, 116;
        180, 109;
        169,  81;
         82,  89
    ];

    [xformed_img, theta] = transform(fixed_pts, moving_pts, moving_img, fixed_img);

    a = theta(1);
    b = theta(2);
    tx = theta(3);
    ty = theta(4);

    s = hypot(a, b);
    phi_deg = atan2d(b, a);

    moved_pts = [
        a * moving_pts(:, 1) - b * moving_pts(:, 2) + tx, ...
        b * moving_pts(:, 1) + a * moving_pts(:, 2) + ty
    ];
    point_errors = sqrt(sum((moved_pts - fixed_pts).^2, 2));
    rmse = sqrt(mean(point_errors .^ 2));

    fprintf('\n===== Problem 1: Similarity Registration =====\n');
    fprintf('theta = [a b tx ty]^T = [%.6f %.6f %.6f %.6f]^T\n', a, b, tx, ty);
    fprintf('scale (s) = %.6f\n', s);
    fprintf('rotation angle (degrees) = %.6f\n', phi_deg);
    fprintf('Reprojection RMSE (pixels) = %.6f\n', rmse);

    figure('Name', 'Problem 1 Registration', 'Color', 'w');
    tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    nexttile; imshow(fixed_img, []); title('1) Fixed Image');
    nexttile; imshow(moving_img, []); title('2) Moving Image');
    nexttile; imshow(xformed_img, []); title('3) Transformed Moving Image');
    nexttile; imshow(abs(im2double(fixed_img) - im2double(xformed_img)), []);
    title('4) Absolute Difference Image');

    fixed_norm = normalize01(double(fixed_img));
    xformed_norm = normalize01(double(xformed_img));
    overlay_rgb = zeros([size(fixed_norm), 3]);
    overlay_rgb(:, :, 1) = xformed_norm;  % red   <- transformed
    overlay_rgb(:, :, 2) = fixed_norm;    % green <- fixed
    overlay_rgb(:, :, 3) = xformed_norm;  % blue  <- transformed

    figure('Name', 'Problem 1 Overlay', 'Color', 'w');
    imshow(overlay_rgb);
    title('Overlay: Fixed (green) and Transformed (magenta)');

    imwrite(uint8(round(255 * overlay_rgb)), 'problem1_overlay.png');

    imwrite(xformed_img, 'problem1_transformed.png');
    diff_img = abs(double(fixed_img) - double(xformed_img));
    diff_norm = normalize01(diff_img);
    imwrite(uint8(round(255 * diff_norm)), ...
        'problem1_difference.png');

    results = struct();
    results.theta = theta;
    results.a = a;
    results.b = b;
    results.tx = tx;
    results.ty = ty;
    results.scale = s;
    results.rotation_deg = phi_deg;
    results.rmse = rmse;
end

function out = normalize01(in)
    in_min = min(in(:));
    in_max = max(in(:));
    if in_max - in_min < eps
        out = zeros(size(in));
    else
        out = (in - in_min) / (in_max - in_min);
    end
end
