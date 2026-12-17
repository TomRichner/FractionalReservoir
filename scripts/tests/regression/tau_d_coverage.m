function [report, result] = tau_d_coverage(test_names, source_file)
% TAU_D_COVERAGE Statement coverage of the model class under named test scripts, and the tau_d lines left unexecuted.
%
%   report = tau_d_coverage()                        % the class tests named below
%   report = tau_d_coverage({'test_SRNNCellTypePairs_tau_d'})
%   [report, result] = tau_d_coverage(names, source_file)
%
% Runs the test SCRIPTS (the repository's tests are scripts, not
% matlab.unittest classes) inside one function-based test with MATLAB's
% CodeCoveragePlugin on SOURCE_FILE (default src/model/SRNNCellTypePairs.m),
% and reads the coverage result. It answers one question for the
% per-neuron dendritic time constant (docs/notes/Per_neuron_tau_d_design.md,
% test G16): is there code that touches tau_d and is never executed by the
% tests?
%
% REPORT fields:
%   tests            the scripts run, and which of them threw
%   statements       [executed, total] of the file
%   functions        [executed, total]
%   tau_d_lines      table: line, executed, text, for every line of the
%                    file that mentions tau_d and holds a statement
%   tau_d_unexecuted the rows of it that were not executed
%   unexecuted_functions  names of the file's functions with no executed
%                    statement
% RESULT is the matlab.coverage.Result, for generateHTMLReport and the like.
%
% A test that fails does not stop the run: coverage is about what was
% executed. No pool. The run is slower than the tests alone.
%
% See also: tau_d_mutation_check, matlab.unittest.plugins.CodeCoveragePlugin
if nargin < 1 || isempty(test_names)
    test_names = {'test_SRNNCellTypePairs_tau_d', 'test_tau_d_two_halves', 'test_tau_d_lyapunov', ...
        'test_SRNNCellTypePairs', 'test_SRNNCellTypePairs_blocks', 'test_SRNNCellTypePairs_noise', ...
        'test_SRNNCellTypePairs_S_c_heterogeneity', 'test_SRNNCellTypePairs_tau_a_spread', ...
        'test_jacobian_times', 'test_lya_window', 'test_lya_K_auto', 'test_noise_seed_schedule', ...
        'test_release_noise_model', 'test_pairs_reproducibility', 'test_pairs_single_celltype', ...
        'test_std_spread', 'test_transient_gain'};
end
if nargin < 2 || isempty(source_file)
    source_file = fullfile(fileparts(which('setup_paths')), 'src', 'model', 'SRNNCellTypePairs.m');
end
scripts_to_run(test_names);
suite = functiontests({@test_scripts});
runner = matlab.unittest.TestRunner.withNoPlugins;
format = matlab.unittest.plugins.codecoverage.CoverageResult;
runner.addPlugin(matlab.unittest.plugins.CodeCoveragePlugin.forFile(source_file, 'Producing', format));
runner.run(suite);
result = format.Result;

report = struct();
report.tests = test_names;
report.threw = scripts_to_run('threw');
[summary_s, detail_s] = coverageSummary(result, 'statement');
[summary_f, detail_f] = coverageSummary(result, 'function');
report.statements = summary_s;
report.functions = summary_f;

% Per statement: the lines it spans and how often it ran. A line that
% mentions tau_d counts as executed when the shortest statement spanning
% it ran (a statement can continue over several lines).
st = detail_s.statement;
first = arrayfun(@(x) double(x.SourceLocation.StartLine), st);
last = arrayfun(@(x) double(x.SourceLocation.EndLine), st);
count = arrayfun(@(x) double(x.ExecutionCount), st);
text = splitlines(string(fileread(source_file)));
mentions = find(contains(text, 'tau_d') & ~startsWith(strtrim(text), '%'));
has_statement = false(size(mentions));
executed = false(size(mentions));
for k = 1:numel(mentions)
    spanning = find(first <= mentions(k) & last >= mentions(k));
    if isempty(spanning); continue; end
    [~, shortest] = min(last(spanning) - first(spanning));
    has_statement(k) = true;
    executed(k) = count(spanning(shortest)) > 0;
end
mentions = mentions(has_statement);
executed = executed(has_statement);
report.tau_d_lines = table(mentions, executed, strtrim(text(mentions)), ...
    'VariableNames', {'line', 'executed', 'text'});
report.tau_d_unexecuted = report.tau_d_lines(~executed, :);

fn = detail_f.function;
ran = arrayfun(@(f) double(f.ExecutionCount) > 0, fn);
report.unexecuted_functions = arrayfun(@(f) string(f.FunctionName), fn(~ran))';
end

function test_scripts(~)
names = scripts_to_run();
threw = {};
for k = 1:numel(names)
    try
        run_script(names{k});
    catch err
        threw{end + 1} = sprintf('%s: %s', names{k}, err.message); %#ok<AGROW>
    end
end
scripts_to_run('set_threw', threw);
end

function run_script(name)
% Its own workspace, its output captured, the random stream and the
% warning state put back, figures it opened closed.
rng_state = rng;
warn_state = warning;
figures_before = findall(groot, 'Type', 'figure');
restore = onCleanup(@() cleanup(rng_state, warn_state, figures_before));
evalc(name);
end

function cleanup(rng_state, warn_state, figures_before)
rng(rng_state);
warning(warn_state);
close(setdiff(findall(groot, 'Type', 'figure'), figures_before));
end

function out = scripts_to_run(varargin)
% The list of scripts, kept between the caller and the test function
% (functiontests takes handles to local functions without arguments).
persistent names threw
out = [];
if nargin == 1 && iscell(varargin{1})
    names = varargin{1}; threw = {};
elseif nargin == 1 && strcmp(varargin{1}, 'threw')
    out = threw;
elseif nargin == 2
    threw = varargin{2};
else
    out = names;
end
end
