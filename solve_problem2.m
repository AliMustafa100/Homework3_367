function results = solve_problem2()
%SOLVE_PROBLEM2 Segment yeast cells with watershed and region growing.

    required_funcs = {
        'imbinarize', 'imopen', 'imclose', 'imfill', 'bwareaopen', ...
        'bwdist', 'imextendedmin', 'imimposemin', 'watershed', ...
        'bwconncomp', 'regionprops', 'bwlabel', 'imregionalmin', 'strel'
    };
    missing = required_funcs(~cellfun(@(fn) exist(fn, 'file') == 2, required_funcs));
    if ~isempty(missing)
        error(['Problem 2 requires Image Processing Toolbox. Missing functions: ', ...
            strjoin(missing, ', ')]);
    end

    I0 = imread('Fig1118(a).tif');
    if ndims(I0) == 3
        I0 = rgb2gray(I0);
    end
    I = im2double(I0);

    ws = watershed_segmentation(I);
    rg = region_growing_segmentation(I);

    fprintf('\n===== Problem 2: Segmentation =====\n');
    fprintf('Watershed -> cells: %d, avg area: %.2f, std: %.2f, min: %.2f, max: %.2f\n', ...
        ws.num_cells, ws.avg_area, ws.std_area, ws.min_area, ws.max_area);
    fprintf('Region growing -> cells: %d, avg area: %.2f, std: %.2f, min: %.2f, max: %.2f\n', ...
        rg.num_cells, rg.avg_area, rg.std_area, rg.min_area, rg.max_area);

    figure('Name', 'Problem 2 Watershed Pipeline', 'Color', 'w');
    tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    nexttile; imshow(I, []); title('Original');
    nexttile; imshow(ws.smooth, []); title('Smoothed');
    nexttile; imshow(ws.fg_mask, []); title('Foreground Mask');
    nexttile; imshow(ws.dist_map, []); title('Distance Map');
    nexttile; imshow(label2rgb(ws.labels, 'jet', 'k', 'shuffle')); title('Watershed Labels');
    nexttile; imshow(ws.cell_mask, []); title(sprintf('Cells (avg area %.1f)', ws.avg_area));

    figure('Name', 'Problem 2 Region Growing Pipeline', 'Color', 'w');
    tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    nexttile; imshow(I, []); title('Original Image');
    nexttile; imshow(rg.smooth, []); title('Smoothed Image');
    nexttile; imshow(rg.fg_mask); title('Foreground Mask (Tightened)');
    nexttile;
    imshow(rg.fg_mask);
    hold on;
    % Visualization-only seed cleanup (does not affect algorithm behavior).
    display_seed_map = rg.seed_mask & rg.fg_mask;
    display_seed_map([1 end], :) = false;
    display_seed_map(:, [1 end]) = false;
    cc_disp = bwconncomp(display_seed_map);
    stats_disp = regionprops(cc_disp, 'Centroid');
    if ~isempty(stats_disp)
        centroids = reshape([stats_disp.Centroid], 2, []).';
        plot(centroids(:, 1), centroids(:, 2), 'r.', 'MarkerSize', 10);
    end
    hold off;
    title('Seed Points Overlay');
    nexttile; imshow(label2rgb(rg.labels, 'parula', 'k', 'shuffle')); title('Region-Growing Labels (Colored)');
    nexttile; imshow(rg.cell_mask, []); title('Final Cleaned Binary Cells');

    imwrite(uint8(ws.cell_mask) * 255, 'problem2_watershed_mask.png');
    imwrite(uint8(rg.cell_mask) * 255, 'problem2_region_growing_mask.png');

    results = struct();
    results.watershed = ws;
    results.region_growing = rg;
end

function out = watershed_segmentation(I)
    smooth = gaussian_smooth_with_fallback(I, 1.0);

    fg = imbinarize(smooth, 'adaptive', 'ForegroundPolarity', 'dark', 'Sensitivity', 0.50);
    fg = imopen(fg, strel('disk', 1, 0));
    fg = imclose(fg, strel('disk', 2, 0));
    fg = imfill(fg, 'holes');
    fg = bwareaopen(fg, 30);
    fg = imerode(fg, strel('disk', 1, 0));

    if exist('bwdist', 'file')
        D = bwdist(~fg);
    else
        error('bwdist not available — requires Image Processing Toolbox');
    end
    Dn = mat2gray(D);
    Dneg = -D;
    Dneg(~fg) = -Inf;

    minima = imextendedmin(Dneg, 0.8);
    Dmod = imimposemin(Dneg, minima);
    L = watershed(Dmod);

    cell_mask = fg & (L > 0);
    cell_mask = bwareaopen(cell_mask, 40);
    cell_mask = imfill(cell_mask, 'holes');

    cc = bwconncomp(cell_mask);
    stats = regionprops(cc, 'Area');
    areas = [stats.Area];

    out = build_output_struct(smooth, fg, Dn, [], bwlabel(cell_mask), cell_mask, cc.NumObjects, areas);
end

function out = region_growing_segmentation(I)
    smooth = gaussian_smooth_with_fallback(I, 1.0);

    fg = imbinarize(smooth, 'adaptive', 'ForegroundPolarity', 'dark', 'Sensitivity', 0.50);
    fg = imopen(fg, strel('disk', 1, 0));
    fg = imclose(fg, strel('disk', 2, 0));
    fg = imfill(fg, 'holes');
    fg = bwareaopen(fg, 30);
    fg = imerode(fg, strel('disk', 1, 0));

    seeds = imregionalmin(smooth);
    seeds = seeds & fg;  % keep seeds only inside foreground mask
    interior_fg = imerode(fg, strel('disk', 3, 0));
    seeds = seeds & interior_fg;  % stronger interior-only seed constraint
    seeds = bwareaopen(seeds, 2);

    [seed_rows, seed_cols] = find(seeds);
    labels = zeros(size(I), 'uint16');
    tol = 0.08;
    label_id = uint16(0);

    for k = 1:numel(seed_rows)
        r0 = seed_rows(k);
        c0 = seed_cols(k);
        if labels(r0, c0) ~= 0
            continue;
        end
        if ~fg(r0, c0)
            continue;
        end

        % Explicit iterative region growing from one seed.
        region_mask = grow_single_region(smooth, fg, r0, c0, tol, labels);
        if nnz(region_mask) < 20
            continue;
        end

        label_id = label_id + 1;
        labels(region_mask) = label_id;
    end

    cell_mask = labels > 0;
    cell_mask = imopen(cell_mask, strel('disk', 1, 0));
    cell_mask = imclose(cell_mask, strel('disk', 1, 0));
    cell_mask = bwareaopen(cell_mask, 40);
    cell_mask = imfill(cell_mask, 'holes');
    labels = bwlabel(cell_mask);

    cc = bwconncomp(cell_mask);
    stats = regionprops(cc, 'Area');
    areas = [stats.Area];

    out = build_output_struct(smooth, fg, [], seeds, labels, cell_mask, cc.NumObjects, areas);
end

function img_smooth = gaussian_smooth_with_fallback(img, sigma)
    if exist('imgaussfilt', 'file')
        img_smooth = imgaussfilt(img, sigma);
    else
        if exist('fspecial', 'file') && exist('imfilter', 'file')
            h = fspecial('gaussian', [5 5], sigma);
            img_smooth = imfilter(img, h, 'replicate');
        else
            k = 5;
            r = floor(k / 2);
            [xx, yy] = meshgrid(-r:r, -r:r);
            h = exp(-(xx .^ 2 + yy .^ 2) / (2 * sigma * sigma));
            h = h / sum(h(:));
            img_smooth = conv2(double(img), h, 'same');
        end
    end
end

function region_mask = grow_single_region(I, fg, r0, c0, tol, labels)
% Queue-based 8-neighborhood region growing.

    [h, w] = size(I);
    region_mask = false(h, w);
    visited = false(h, w);

    max_queue = h * w;
    queue = zeros(max_queue, 2);
    head = 1;
    tail = 1;
    queue(tail, :) = [r0, c0];
    visited(r0, c0) = true;

    region_sum = 0;
    region_count = 0;
    seed_intensity = I(r0, c0);

    nbr = [
        -1, -1; -1, 0; -1, 1;
         0, -1;          0, 1;
         1, -1;  1, 0;  1, 1
    ];

    while head <= tail
        r = queue(head, 1);
        c = queue(head, 2);
        head = head + 1;

        if ~fg(r, c) || labels(r, c) ~= 0
            continue;
        end

        current_mean = seed_intensity;
        if region_count > 0
            current_mean = region_sum / region_count;
        end

        if abs(I(r, c) - current_mean) > tol
            continue;
        end

        if region_mask(r, c)
            continue;
        end

        region_mask(r, c) = true;
        region_sum = region_sum + I(r, c);
        region_count = region_count + 1;

        for t = 1:8
            rr = r + nbr(t, 1);
            cc = c + nbr(t, 2);
            if rr < 1 || rr > h || cc < 1 || cc > w
                continue;
            end
            if visited(rr, cc)
                continue;
            end
            visited(rr, cc) = true;
            tail = tail + 1;
            queue(tail, :) = [rr, cc];
        end
    end
end

function out = build_output_struct(smooth, fg_mask, dist_map, seed_mask, labels, cell_mask, num_cells, areas)
    out = struct();
    out.smooth = smooth;
    out.fg_mask = fg_mask;
    out.dist_map = dist_map;
    out.seed_mask = seed_mask;
    out.labels = labels;
    out.cell_mask = cell_mask;
    out.num_cells = num_cells;

    if isempty(areas)
        out.avg_area = 0;
        out.std_area = 0;
        out.min_area = 0;
        out.max_area = 0;
    else
        out.avg_area = mean(areas);
        out.std_area = std(double(areas));
        out.min_area = min(areas);
        out.max_area = max(areas);
    end
end
