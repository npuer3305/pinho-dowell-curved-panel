function [assignment, totalCost] = minimumCostModeAssignment(cost)
%MINIMUMCOSTMODEASSIGNMENT Globally assign rows to distinct columns.
% Uses the rectangular Hungarian shortest-augmenting-path algorithm.
% Each row is assigned exactly once; unused columns are permitted.

validateattributes(cost, {'numeric'}, {'2d', 'real', 'nonempty'});
[nRow, nColumn] = size(cost);
if nRow > nColumn
    error("minimumCostModeAssignment:shape", ...
        "The number of candidate columns must be at least the row count.");
end
if any(~isfinite(cost), "all")
    error("minimumCostModeAssignment:finite", ...
        "Assignment costs must be finite.");
end

% Column one is the algorithmic dummy column.  p(j) is the row currently
% matched to augmented column j; way stores the augmenting predecessor.
u = zeros(nRow, 1);
v = zeros(nColumn+1, 1);
p = zeros(nColumn+1, 1);
way = zeros(nColumn+1, 1);

for row = 1:nRow
    p(1) = row;
    dummyColumn = 1;
    minimumSlack = inf(nColumn+1, 1);
    used = false(nColumn+1, 1);
    while true
        used(dummyColumn) = true;
        activeRow = p(dummyColumn);
        delta = inf;
        nextColumn = 0;
        for column = 2:nColumn+1
            if used(column)
                continue;
            end
            reducedCost = cost(activeRow, column-1) ...
                - u(activeRow) - v(column);
            if reducedCost < minimumSlack(column)
                minimumSlack(column) = reducedCost;
                way(column) = dummyColumn;
            end
            if minimumSlack(column) < delta
                delta = minimumSlack(column);
                nextColumn = column;
            end
        end

        if ~isfinite(delta) || nextColumn == 0
            error("minimumCostModeAssignment:noAssignment", ...
                "No finite complete row assignment exists.");
        end
        for column = 1:nColumn+1
            if used(column)
                matchedRow = p(column);
                if matchedRow > 0
                    u(matchedRow) = u(matchedRow)+delta;
                end
                v(column) = v(column)-delta;
            elseif column > 1
                minimumSlack(column) = minimumSlack(column)-delta;
            end
        end
        dummyColumn = nextColumn;
        if p(dummyColumn) == 0
            break;
        end
    end

    while true
        previousColumn = way(dummyColumn);
        p(dummyColumn) = p(previousColumn);
        dummyColumn = previousColumn;
        if dummyColumn == 1
            break;
        end
    end
end

assignment = zeros(nRow, 1);
for column = 2:nColumn+1
    if p(column) > 0
        assignment(p(column)) = column-1;
    end
end
if any(assignment == 0)
    error("minimumCostModeAssignment:incomplete", ...
        "The assignment algorithm returned an incomplete matching.");
end
linearIds = sub2ind(size(cost), (1:nRow).', assignment);
totalCost = sum(cost(linearIds));
end
