function folder = export_folder(name, run_profile)
%EXPORT_FOLDER Folder for the exported data of a paper script.
%   folder = eepn.io.export_folder(name)
%   folder = eepn.io.export_folder(name, run_profile)
%   returns eepn_jlt_shared/data/<name>, the data folder read by the TikZ figures of the paper, for
%   scripts without run profile and for run_profile 'production'. <name> is the folder that the TikZ
%   file reads. Any other profile (e.g. 'smoke', 'timing') returns <tempdir>/<name>_<run_profile>,
%   so a test run with save_results = true never overwrites the data of the paper figures.
%   The path is built from the location of Code/, not from the current MATLAB folder.

    if nargin >= 2 && ~strcmp(run_profile, 'production')
        folder = fullfile(tempdir, [name '_' run_profile]);
        return
    end
    code_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    project_dir = fileparts(code_dir);
    folder = fullfile(project_dir, 'eepn_jlt_shared', 'data', name);
end
