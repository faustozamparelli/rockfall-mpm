function P = crack_polyline(x_top, y_top, y_bot, tilt_deg, n)
% Straight crack polyline hinged at its top point (x_top, y_top).
%   y_bot    : elevation of the crack tip (y_bot < y_top)
%   tilt_deg : angle from the vertical, in degrees. Positive = tilted backwards,
%              i.e. going down the crack moves inland (towards -x, away from the
%              cliff face). Negative = the tip moves towards the face.
%   n        : number of vertices (>= 2). A straight crack only needs 2; more
%              vertices just make it easy to bend the crack later.
%   P        : n-by-2 [x y], vertices ordered from top to tip
    if nargin < 5, n = 2; end
    if y_bot >= y_top
        error('crack_polyline: y_bot must be below y_top');
    end
    y = linspace(y_top, y_bot, n).';
    x = x_top - (y_top - y) * tand(tilt_deg);
    P = [x, y];
end
