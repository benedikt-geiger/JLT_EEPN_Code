function file_path = write_run_info(out_dir, script_path, parameters, cfg, written_files, summary)
%WRITE_RUN_INFO Record when, with which code and which parameters exported data were made.
%   file_path = eepn.io.write_run_info(out_dir, script_path, parameters, cfg, written_files)
%   file_path = eepn.io.write_run_info(..., summary)
%   script_path is mfilename('fullpath') of the calling script.
%   writes run_info_<script>.json to out_dir with
%     script, git_commit, git_uncommitted_changes  the code (path relative to Code/; an empty
%                                                  change list means the commit is the code exactly)
%     date, matlab_version, computer               the environment
%     parameters                                   the struct given by the script (its parameter block)
%     cfg                                          scalars, strings and vectors with up to 20 elements
%     written_files                                file names written to out_dir by this run
%     summary                                      optional struct of key results
%   Read it back with jsondecode(fileread(file_path)).

    code_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    [~, script_name] = fileparts(script_path);

    % mfilename('fullpath') of the calling script has no extension.
    info.script = [strrep(erase(script_path, [code_dir filesep]), filesep, '/') '.m'];
    info.git_commit = git_output(code_dir, 'rev-parse HEAD');
    changes = strtrim(splitlines(git_output(code_dir, 'status --porcelain')));   % e.g. "M path", "?? path"
    info.git_uncommitted_changes = changes(strlength(changes) > 0);
    info.date = char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss'));
    info.matlab_version = version;
    info.computer = computer;
    info.parameters = parameters;
    info.cfg = small_fields(cfg);
    info.written_files = written_files;
    if nargin >= 6
        info.summary = summary;
    end

    file_path = fullfile(out_dir, ['run_info_' script_name '.json']);
    file_id = fopen(file_path, 'w');
    if file_id < 0
        error('eepn:io:cannotOpen', 'Cannot open %s for writing.', file_path);
    end
    fprintf(file_id, '%s\n', jsonencode(info, 'PrettyPrint', true));
    fclose(file_id);
end

function text = git_output(code_dir, arguments)
    [status, text] = system(sprintf('git -C "%s" %s', code_dir, arguments));
    if status ~= 0
        text = 'unknown (git failed)';
    end
    text = strtrim(text);
end

function reduced = small_fields(cfg)
% Large arrays (time and frequency axes, symbol sequences) would bloat the file without
% documenting a parameter.
    reduced = struct();
    for field = fieldnames(cfg).'
        value = cfg.(field{1});
        is_small_number = (isnumeric(value) || islogical(value)) && numel(value) <= 20;
        if ischar(value) || isstring(value) || is_small_number
            reduced.(field{1}) = value;
        end
    end
end
