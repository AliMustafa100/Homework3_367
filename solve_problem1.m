function solve_problem1()
%SOLVE_PROBLEM1 Run similarity registration on homework images.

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

    [xformed_img, theta] = xformed_image_transform(fixed_pts, moving_pts, moving_img);

    a = theta(1); b = theta(2); tx = theta(3); ty = theta(4);
    s = hypot(a, b);
    phi_deg = atan2d(b, a);

    fprintf('Estimated theta = [a b tx ty]^T = [%.6f %.6f %.6f %.6f]^T\n', a, b, tx, ty);
    fprintf('Scale s = %.6f\n', s);
    fprintf('Rotation phi = %.6f degrees\n', phi_deg);

    figure('Name', 'Problem 1 Registration', 'Color', 'w');
    subplot(1, 3, 1); imshow(fixed_img, []); title('Fixed Image');
    subplot(1, 3, 2); imshow(moving_img, []); title('Moving Image');
    subplot(1, 3, 3); imshow(xformed_img, []); title('Transformed Moving Image');

    figure('Name', 'Overlay', 'Color', 'w');
    imshowpair(fixed_img, xformed_img, 'falsecolor');
    title('Overlay: Fixed (green) vs Transformed (magenta)');

    imwrite(xformed_img, 'problem1_transformed.png');
end
