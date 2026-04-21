function solve_problem2()
%SOLVE_PROBLEM2 Segment yeast cells with watershed and region growing.

    I0 = imread('Fig1118(a).tif');
    if ndims(I0) == 3
        I0 = rgb2gray(I0);
    end
    I = im2double(I0);

    ws = watershed_segmentation(I);
    rg = region_growing_segmentation(I);

    fprintf('Watershed: %d cells, average area = %.2f pixels\n', ws.num_cells, ws.avg_area);
    fprintf('Region growing: %d cells, average area = %.2f pixels\n', rg.num_cells, rg.avg_area);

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
    nexttile; imshow(I, []); title('Original');
    nexttile; imshow(rg.smooth, []); title('Smoothed');
    nexttile; imshow(rg.fg_mask, []); title('Foreground Mask');
    nexttile; imshow(rg.seed_mask, []); title('Seed Points');
    nexttile; imshow(label2rgb(rg.labels, 'parula', 'k', 'shuffle')); title('Region-Growing Labels');
    nexttile; imshow(rg.cell_mask, []); title(sprintf('Cells (avg area %.1f)', rg.avg_area));

    imwrite(uint8(ws.cell_mask) * 255, 'problem2_watershed_mask.png');
    imwrite(uint8(rg.cell_mask) * 255, 'problem2_region_growing_mask.png');
end

function out = watershed_segmentation(I)
    smooth = imgaussfilt(I, 1.0);

    fg = imbinarize(smooth, 'adaptive', 'ForegroundPolarity', 'dark', 'Sensitivity', 0.50);
    fg = imopen(fg, strel('disk', 1, 0));
    fg = imclose(fg, strel('disk', 2, 0));
    fg = imfill(fg, 'holes');
    fg = bwareaopen(fg, 30);

    D = bwdist(~fg);
    Dn = mat2gray(D);
    Dneg = -D;
    Dneg(~fg) = -Inf;

    minima = imextendedmin(Dneg, 0.8);
    Dmod = imimposemin(Dneg, minima);
    L = watershed(Dmod);

    cell_mask = fg & (L > 0);
    cell_mask = bwareaopen(cell_mask, 40);

    cc = bwconncomp(cell_mask);
    stats = regionprops(cc, 'Area');
    areas = [stats.Area];

    out = struct();
    out.smooth = smooth;
    out.fg_mask = fg;
    out.dist_map = Dn;
    out.labels = bwlabel(cell_mask);
    out.cell_mask = cell_mask;
    out.num_cells = cc.NumObjects;
    if isempty(areas)
        out.avg_area = 0;
    else
        out.avg_area = mean(areas);
    end
end

function out = region_growing_segmentation(I)
    smooth = imgaussfilt(I, 1.0);

    fg = imbinarize(smooth, 'adaptive', 'ForegroundPolarity', 'dark', 'Sensitivity', 0.50);
    fg = imopen(fg, strel('disk', 1, 0));
    fg = imclose(fg, strel('disk', 2, 0));
    fg = imfill(fg, 'holes');
    fg = bwareaopen(fg, 30);

    seeds = imregionalmin(smooth) & fg;
    seeds = bwareaopen(seeds, 2);

    [sy, sx] = find(seeds);
    labels = zeros(size(I), 'uint16');
    tol = 0.08;
    label_id = uint16(0);

    for k = 1:numel(sx)
        mask_k = grayconnected(smooth, sy(k), sx(k), tol) & fg;
        new_pixels = mask_k & (labels == 0);
        if nnz(new_pixels) < 20
            continue;
        end
        label_id = label_id + 1;
        labels(new_pixels) = label_id;
    end

    cell_mask = labels > 0;
    cell_mask = imopen(cell_mask, strel('disk', 1, 0));
    cell_mask = imclose(cell_mask, strel('disk', 1, 0));
    cell_mask = bwareaopen(cell_mask, 40);
    labels = bwlabel(cell_mask);

    cc = bwconncomp(cell_mask);
    stats = regionprops(cc, 'Area');
    areas = [stats.Area];

    out = struct();
    out.smooth = smooth;
    out.fg_mask = fg;
    out.seed_mask = seeds;
    out.labels = labels;
    out.cell_mask = cell_mask;
    out.num_cells = cc.NumObjects;
    if isempty(areas)
        out.avg_area = 0;
    else
        out.avg_area = mean(areas);
    end
end
