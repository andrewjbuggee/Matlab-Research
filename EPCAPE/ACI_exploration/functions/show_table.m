%% Print a table without quotation marks around its text
%
% DESCRIPTION:
%   disp puts every string of a table in quotation marks, which makes it
%   wider and harder to read. Categorical columns are printed without them,
%   so the text columns are turned into categories before printing. The
%   table of the caller does not change.
%
% INPUTS:
%   T - table
%
% By Andrew John Buggee, with help from Claude
%%

function show_table(T)

for vv = 1:width(T)
    if isstring(T.(vv))
        T.(vv) = categorical(T.(vv), unique(T.(vv), 'stable'));
    end
end

disp(T);

end
