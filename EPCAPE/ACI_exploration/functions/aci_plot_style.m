%% Colors, font sizes and marker sizes shared by every figure of the ACI exploration
%
% DESCRIPTION:
%   One place for the figure styling, so that all figures look alike and a
%   change (a color, a font size) is made once.
%
%   The colors: a single-hue blue ramp (light to dark) for ORDERED groups
%   such as low / middle / high aerosol, because the eye reads a light-to-
%   dark ramp as "less to more"; three distinct hues for UNORDERED
%   categories; near-black and grey for text and reference lines.
%
% OUTPUTS:
%   style - struct with the fields
%       color.ink, color.inkSoft, color.grid    text, secondary text, grid lines
%       color.blue, color.orange, color.green   unordered categories
%       color.ordinal3                          3 x 3: light, medium, dark blue (ordered groups)
%       color.reference                         reference lines (theory, zero)
%       color.band                              shaded bands
%       font.tick, font.label, font.title, font.note   font sizes, points
%       marker.point, marker.bin                marker sizes (scatter area, plot size)
%       line.fit, line.reference                line widths, points
%       resolution_dpi                          resolution of the saved PNG files
%
% By Andrew John Buggee, with help from Claude
%%

function style = aci_plot_style()

% ----- text and furniture -----
style.color.ink       = [0.043 0.043 0.043];      % #0b0b0b
style.color.inkSoft   = [0.322 0.318 0.306];      % #52514e
style.color.grid      = [0.900 0.900 0.890];
style.color.reference = [0.322 0.318 0.306];
style.color.band      = [0.930 0.930 0.920];

% ----- unordered categories -----
style.color.blue   = [0.165 0.471 0.839];         % #2a78d6
style.color.orange = [0.922 0.408 0.204];         % #eb6834
style.color.green  = [0.106 0.686 0.478];         % #1baf7a

% ----- ordered groups: low, middle, high -----
style.color.ordinal3 = [0.525 0.714 0.937;        % #86b6ef  low
                        0.165 0.471 0.839;        % #2a78d6  middle
                        0.051 0.212 0.420];       % #0d366b  high

% ----- sizes -----
style.font.tick  = 9;
style.font.label = 10;
style.font.title = 10;
style.font.note  = 8.5;

style.marker.point = 9;       % area of scatter markers, points^2
style.marker.bin   = 6;       % size of the binned-median markers, points

style.line.fit       = 1.6;
style.line.reference = 1.0;

style.resolution_dpi = 200;

end
