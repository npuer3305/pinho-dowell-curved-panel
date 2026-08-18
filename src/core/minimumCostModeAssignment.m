function [assignment, totalCost] = minimumCostModeAssignment(cost)
%MINIMUMCOSTMODEASSIGNMENT 将行全局分配给不同的列。
% 使用矩形匈牙利最短增广路径算法。
% 每行只分配一次；允许未使用的列。

validateattributes(cost, {'numeric'}, {'2d', 'real', 'nonempty'});
[nRow, nColumn] = size(cost);
if nRow > nColumn
    error("minimumCostModeAssignment:shape", ...
        "候选列的数量必须至少等于行数。");
end
if any(~isfinite(cost), "all")
    error("minimumCostModeAssignment:finite", ...
        "分配成本必须是有限的。");
end

% 第一列是算法虚拟列。  p(j) 是当前行
% 与增广列 j 匹配； way 存储增广前驱。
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
                "不存在有限的完整行分配。");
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
        "分配算法返回不完全匹配。");
end
linearIds = sub2ind(size(cost), (1:nRow).', assignment);
totalCost = sum(cost(linearIds));
end
