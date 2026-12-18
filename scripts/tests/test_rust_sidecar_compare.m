function tests = test_rust_sidecar_compare
%TEST_RUST_SIDECAR_COMPARE The pairing and classes of rust_sidecar_compare on small sidecar texts.
%
% No run, no MATLAB stage: two short markdown texts with known numbers.
tests = functiontests(localfunctions);
end

function test_equal_last_digit_differs(tc)
a = sprintf(['# Fig\n\n| network | condition | value |\n|---|---|---|\n' ...
    '| reference | sfa1_std1 | 0.992 [0.972, 1.016] |\n| EEx1p5 | no_adaptation | +3.109 |\n']);
b = sprintf(['# Fig\n\n| network | condition | value |\n|---|---|---|\n' ...
    '| reference | sfa1_std1 | 0.992 [0.973, 1.050] |\n| EEx1p5 | no_adaptation | +3.109 |\n']);
R = rust_sidecar_compare(a, b);
verifyEqual(tc, height(R), 4);   % no number in sfa1_std1, EEx1p5 or "# Fig"
verifyEqual(tc, R.class', {'equal', 'last_digit', 'differs', 'equal'});
verifyEqual(tc, R.line_a', [5 5 5 6]);
verifyEqual(tc, R.pos_a', [1 2 3 1]);
verifyEqual(tc, R.rel(3), abs(1.016 - 1.050) / 1.050, 'AbsTol', 1e-12);
end

function test_coarser_precision_is_the_unit(tc)
R = rust_sidecar_compare('x 0.1 y', 'x 0.11 y');
verifyEqual(tc, R.class, {'last_digit'});
R = rust_sidecar_compare('x 1.5e-3 y', 'x 1.7e-3 y');
verifyEqual(tc, R.class, {'differs'});
R = rust_sidecar_compare('x 1.00 y', 'x 1 y');
verifyEqual(tc, R.class, {'equal'});
end

function test_backticks_and_words_carry_no_numbers(tc)
R = rust_sidecar_compare('`C:\run\MC_20261202_trials15.mat` seed s9-10 EEx1p5 5d7127eb', ...
    '`/Volumes/run/MC_20261218_trials15.mat` seed s9-10 EEx1p5 5d7127eb');
verifyEqual(tc, height(R), 0);
end

function test_inserted_and_removed_lines(tc)
% A line removed and one inserted with another count of numbers.
a = sprintf('A 1\nB 2\nC 3\n');
b = sprintf('A 1\nnew 9 8\nC 3\n');
R = rust_sidecar_compare(a, b);
verifyEqual(tc, sort(R.class)', sort({'equal', 'equal', 'only_a', 'only_b', 'only_b'}));
end

function test_loose_pairing_in_a_changed_line(tc)
% The words of a line differ, its count of numbers does not: paired loosely.
a = sprintf('head 1\nStage time: 1.7 min on 13 workers\ntail 2\n');
b = sprintf('head 1\nStage time: 0.9 min on 9 threads\ntail 2\n');
R = rust_sidecar_compare(a, b);
loose = R(R.loose, :);
verifyEqual(tc, height(loose), 2);
verifyEqual(tc, loose.class', {'differs', 'differs'});
end

function test_blank_lines_keep_line_numbers(tc)
R = rust_sidecar_compare(sprintf('a\n\n\nx 5\n'), sprintf('a\n\n\nx 5\n'));
verifyEqual(tc, R.line_a, 4);
end
