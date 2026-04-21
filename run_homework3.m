function run_homework3()
%RUN_HOMEWORK3 Run both Homework 3 problems in sequence.

    clc;
    close all;

    fprintf('Running Homework 3...\n');
    p1 = solve_problem1();
    p2 = solve_problem2();

    fprintf('\n===== Summary =====\n');
    fprintf('Problem 1 RMSE: %.6f pixels\n', p1.rmse);
    fprintf('Problem 2 Watershed cells: %d, avg area: %.2f\n', ...
        p2.watershed.num_cells, p2.watershed.avg_area);
    fprintf('Problem 2 Region growing cells: %d, avg area: %.2f\n', ...
        p2.region_growing.num_cells, p2.region_growing.avg_area);
end
