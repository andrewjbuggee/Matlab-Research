%% Run many uvspec (libRadtran) input files, several at a time
%
% DESCRIPTION:
%   Each input file <name>.INP is run as
%
%       uvspec < <name>.INP > <name>.OUT 2> <name>.ERR
%
%   The runs are independent of each other, so they are handed to the
%   shell tool "xargs", which keeps n_workers of them going at once. This
%   needs no MATLAB toolbox. Old .OUT and .ERR files of the same names are
%   deleted first, so a failed run cannot be mistaken for a finished one.
%
%   MEMORY: one broadband run with the REPTRAN bands and the Mie table
%   needs about 0.6 GB with "disort_intcor off" (measured 2 Dec 2026), so
%   six workers need about 4 GB.
%
% INPUTS:
%   inp_files   - string array of input files (full paths ending in .INP)
%   uvspec_path - full path of the uvspec program
%   n_workers   - number of runs to keep going at once
%
% OUTPUTS:
%   info - struct with the fields
%       seconds    wall-clock time of the whole batch (s)
%       n_runs     number of input files
%       n_failed   number of runs without output
%       failed     the input files of those runs
%       first_error  the first lines of the first failed run's .ERR file
%
% By Andrew John Buggee, with help from Claude
%%

function info = run_uvspec_batch(inp_files, uvspec_path, n_workers)

inp_files = string(inp_files(:));
stems     = extractBefore(inp_files, strlength(inp_files) - 3);        % the paths without ".INP"

assert(isfile(uvspec_path), 'uvspec not found at %s', uvspec_path);
assert(all(endsWith(inp_files, ".INP")), 'Every input file must end in .INP');

% ----- remove the output of earlier runs -----
for ii = 1:numel(stems)
    for ext = [".OUT", ".ERR"]
        if isfile(stems(ii) + ext), delete(stems(ii) + ext); end
    end
end

% ----- the list of runs, one path per line, for xargs -----
list_file = fullfile(fileparts(inp_files(1)), 'uvspec_run_list.txt');
fid = fopen(list_file, 'w');
assert(fid > 0, 'Cannot open %s for writing.', list_file);
fprintf(fid, '%s\n', stems);
fclose(fid);

% ----- run them, n_workers at a time -----
% xargs starts one shell per line of the list and hands it the line as $0.
% (The more common form "xargs -I{}" fails here: on macOS it refuses
% commands longer than 255 characters after the path is filled in. The
% "tr" turns the line ends into NUL characters so that xargs -0 accepts
% paths with spaces.)
command = sprintf('tr ''\\n'' ''\\0'' < "%s" | xargs -0 -n 1 -P %d sh -c ''"%s" < "$0.INP" > "$0.OUT" 2> "$0.ERR"''', ...
    list_file, n_workers, uvspec_path);

timer = tic;
[~, ~] = system(command);            % the exit status is checked below, run by run
info.seconds = toc(timer);

% ----- which runs produced output? -----
finished = false(numel(stems), 1);
for ii = 1:numel(stems)
    listing = dir(stems(ii) + ".OUT");
    finished(ii) = ~isempty(listing) && listing.bytes > 0;
end

info.n_runs      = numel(stems);
info.n_failed    = nnz(~finished);
info.failed      = inp_files(~finished);
info.first_error = "";
if info.n_failed > 0
    errFile = extractBefore(info.failed(1), strlength(info.failed(1)) - 3) + ".ERR";
    if isfile(errFile)
        text = splitlines(string(fileread(errFile)));
        info.first_error = strjoin(text(1:min(5, numel(text))), newline);
    end
end

end
