function titles = rust_import_condition_titles(names, source)
%RUST_IMPORT_CONDITION_TITLES The display titles MATLAB's stages save beside their condition names.
%
%   titles = rust_import_condition_titles(names, 'manuscript_style')
%   titles = rust_import_condition_titles(names, 'srnn_condition_titles')
%
% A stage of the transient group saves condition_titles (and
% results.title), the text a figure prints over a condition. The crate does
% not hold MATLAB's text tables; these are looked up, by name, in the
% table the stage itself reads, so that the text is the stage's to the
% character:
%   'manuscript_style'        manuscript_style().condition_title, and the
%                             name with '_' as ' ' where it has none
%                             (run_eig_heatmap, run_transient_gain: their
%                             local function pretty)
%   'manuscript_style_or_name'  the same table, and the name itself where it
%                             has none (run_local_lyapunov's spectra file)
%   'srnn_condition_titles'   srnn_condition_titles() (local_lyapunov_run_setup:
%                             the data file)
% A lookup of display text: no number is computed.
%
% See also: rust_import_eig_heatmap, rust_import_transient_gain, rust_import_local_lyapunov

arguments
    names cell
    source (1,:) char {mustBeMember(source, {'manuscript_style', 'manuscript_style_or_name', 'srnn_condition_titles'})}
end
titles = names;
switch source
    case 'manuscript_style'
        st = manuscript_style();
        for k = 1:numel(names)
            if st.condition_title.isKey(names{k}); titles{k} = st.condition_title(names{k});
            else; titles{k} = strrep(names{k}, '_', ' '); end
        end
    case 'manuscript_style_or_name'
        st = manuscript_style();
        for k = 1:numel(names)
            if st.condition_title.isKey(names{k}); titles{k} = st.condition_title(names{k}); end
        end
    case 'srnn_condition_titles'
        map = srnn_condition_titles();
        titles = cellfun(@(n) map(n), names, 'UniformOutput', false);
end
end
