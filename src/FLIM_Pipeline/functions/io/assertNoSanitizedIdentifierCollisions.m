function assertNoSanitizedIdentifierCollisions(identifiers, identifierKind)
%ASSERTNOSANITIZEDIDENTIFIERCOLLISIONS Prevent silent field/path overwrites.

if nargin < 2 || isempty(identifierKind)
    identifierKind = 'identifiers';
end
identifiers = cellstr(string(identifiers(:)));
if isempty(identifiers)
    return;
end
sanitized = matlab.lang.makeValidName(identifiers, 'ReplacementStyle', 'underscore');

% Output directories may live on a case-insensitive filesystem.  Treat
% case-only differences as collisions as well as MATLAB-field collisions.
[~, ~, groupIndex] = unique(lower(string(sanitized)));
counts = accumarray(groupIndex, 1);
collisionGroups = find(counts > 1);
if isempty(collisionGroups)
    return;
end

details = cell(numel(collisionGroups), 1);
for i = 1:numel(collisionGroups)
    members = identifiers(groupIndex == collisionGroups(i));
    details{i} = sprintf('%s -> %s', strjoin(members, ', '), ...
        sanitized{find(groupIndex == collisionGroups(i), 1)});
end
error('assertNoSanitizedIdentifierCollisions:Collision', ...
    ['Distinct %s collapse to the same sanitized output identifier. ' ...
     'Rename them before running to prevent silent overwrites: %s'], ...
    identifierKind, strjoin(details, '; '));

end
