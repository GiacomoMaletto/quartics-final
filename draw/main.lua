local json = require("dkjson")   -- or cjson
local inspect = require("inspect")
local function pprint(x)
    print(inspect(x))
end

local sw, sh = love.graphics.getDimensions()
love.graphics.setBackgroundColor(1, 1, 1)

local V, M = unpack(require "vector")

-- local n
-- local n = {2,2,2,2,2,2}
-- local W = {{1,1,0,1,0,0},{1,0,1,1,0,0},{1,1,1,0,0,0},{1,1,0,0,1,0}}
-- local T = {{2, {1,0}}, {3, {1,0,1,0}}, {5, {1,0,1,0,1,0}}}

-- local Tn = {0,1,2,0,3,0,0,4,0,0,0,0,0,0,0,0}


-- local f_pairs = {
--     {{1,6}, {2,3}, {4,5}},
--     {{1,2}, {3,6}, {4,5}},
--     {{1,6}, {2,5}, {3,4}},
--     {{1,4}, {2,3}, {5,6}}
-- }

-- local fa_nv
-- local fa_nv = {
--     {n[1], n[2], n[3]},
--     {n[1], n[5], n[6]},
--     {n[4], n[2], n[6]},
--     {n[4], n[5], n[3]}
-- }

local function dyck_pairs(word)
    local stack = {}
    local pairs = {}

    for i, v in ipairs(word) do
        if v == 1 or v == true then
            table.insert(stack, i)
        else
            local j = table.remove(stack)
            table.insert(pairs, {j, i})
        end
    end

    table.sort(pairs, function(a, b)
        return a[1] < b[1]
    end)

    return pairs
end

local function v_to_coord(i, a_nv)
    local ix = i
    local iy = ix - a_nv[1]
    local iz = iy - a_nv[2]
    if iy <= 0 then
    return {0, 1 - (i - 0.5)/a_nv[1]}
    elseif iz <= 0 then
        return {(iy - 0.5)/a_nv[2], 0}
    else
        local on_a_line = {1 - (iz - 0.5)/(a_nv[3]), (iz - 0.5)/(a_nv[3])}
        return V.normalize(on_a_line)
    end
end

local function v_to_axis(i, a_nv)
    if i <= a_nv[1] then return 1
    elseif i <= a_nv[1] + a_nv[2] then return 2
    else return 3 end
end

-- local function ccw(A,B,C)
--     return (C[2]-A[2]) * (B[1]-A[1]) > (B[2]-A[2]) * (C[1]-A[1])
-- end

-- -- Return true if line segments AB and CD intersect
-- local function intersect(A,B,C,D)
--     return(ccw(A,C,D) ~= ccw(B,C,D) and ccw(A,B,C) ~= ccw(A,B,D))
-- end

-- local function has_intersection(s1, s2)
--     return intersect(s1[1], s1[2], s2[1], s2[2])
-- end


local function dot(ax, ay, bx, by)
    return ax * bx + ay * by
end

local function cross(ax, ay, bx, by)
    return ax * by - ay * bx
end

local function clamp(t, a, b)
    if t < a then return a end
    if t > b then return b end
    return t
end

local function point_segment_distance(px, py, ax, ay, bx, by)
    local vx, vy = bx - ax, by - ay
    local wx, wy = px - ax, py - ay
    local len2 = dot(vx, vy, vx, vy)

    if len2 == 0 then
        local dx, dy = px - ax, py - ay
        return math.sqrt(dx*dx + dy*dy)
    end

    local t = clamp(dot(wx, wy, vx, vy) / len2, 0, 1)
    local qx, qy = ax + t * vx, ay + t * vy
    local dx, dy = px - qx, py - qy
    return math.sqrt(dx*dx + dy*dy)
end

local function segments_intersect(ax, ay, bx, by, cx, cy, dx, dy)
    local function orient(px, py, qx, qy, rx, ry)
        return cross(qx - px, qy - py, rx - px, ry - py)
    end

    local o1 = orient(ax, ay, bx, by, cx, cy)
    local o2 = orient(ax, ay, bx, by, dx, dy)
    local o3 = orient(cx, cy, dx, dy, ax, ay)
    local o4 = orient(cx, cy, dx, dy, bx, by)

    return o1 * o2 <= 0 and o3 * o4 <= 0
end

local function segment_distance(s1, s2)
    local x1, y1, x2, y2 = s1[1][1], s1[1][2], s1[2][1], s1[2][2]
    local x3, y3, x4, y4 = s2[1][1], s2[1][2], s2[2][1], s2[2][2]
    if segments_intersect(x1, y1, x2, y2, x3, y3, x4, y4) then
        return 0
    end

    local d1 = point_segment_distance(x1, y1, x3, y3, x4, y4)
    local d2 = point_segment_distance(x2, y2, x3, y3, x4, y4)
    local d3 = point_segment_distance(x3, y3, x1, y1, x2, y2)
    local d4 = point_segment_distance(x4, y4, x1, y1, x2, y2)

    return math.min(d1, d2, d3, d4)
end


local polygons
local function make_polygons(fa_nv, f_pairs, Tn)
    local polygons = {}
    for f = 1, 4 do
        local pairs = f_pairs[f]
        local a_nv = fa_nv[f]

        local same_axis_ip = {}
        local different_axis_ip = {}
        for ip, p in ipairs(pairs) do
            if v_to_axis(p[1], a_nv) == v_to_axis(p[2], a_nv) then
                same_axis_ip[#same_axis_ip+1] = ip
            else
                different_axis_ip[#different_axis_ip+1] = ip
            end
        end

        -- start doing the segments
        local segments = {}

        for _, ip in ipairs(different_axis_ip) do
            local c1 = v_to_coord(pairs[ip][1], a_nv)
            local c2 = v_to_coord(pairs[ip][2], a_nv)
            segments[#segments+1] = {{c1, c2}, ip}
        end

        for _, ip in ipairs(same_axis_ip) do
            local a = v_to_axis(pairs[ip][1], a_nv)
            local c1 = v_to_coord(pairs[ip][1], a_nv)
            local c2 = v_to_coord(pairs[ip][2], a_nv)
            local lambda = 1
            local c3
            local intersection
            repeat
                lambda = lambda * 0.7
                if a == 1 then
                    c3 = {math.abs(c1[2] - c2[2])/2*lambda, (c1[2] + c2[2])/2}
                elseif a == 2 then
                    c3 = {(c1[1] + c2[1])/2, math.abs(c1[1] - c2[1])/2*lambda}
                else
                    local theta = math.atan2((c1[2]+c2[2])/2, (c1[1]+c2[1])/2)
                    c3 = V.scale(1-lambda, {math.cos(theta), math.sin(theta)})
                end
                intersection = false
                for is = 1, #segments do
                    intersection = intersection or
                        (segment_distance(segments[is][1], {c1, c3}) < V.dist(V.scale(0.5, V.add(c1, c2)), c3)/5) or
                        (segment_distance(segments[is][1], {c3, c2}) < V.dist(V.scale(0.5, V.add(c1, c2)), c3)/5)
                        -- has_intersection(segments[is][1], {c1, c3}) or
                        -- has_intersection(segments[is][1], {c3, c2})
                end
            until (not intersection)
            segments[#segments+1] = {{c1, c3}, ip}
            segments[#segments+1] = {{c3, c2}, ip}
        end
        -- done doing the segments
        
        -- invert the segments
        local ip_segments = {}
        for _, s in ipairs(segments) do
            if ip_segments[s[2]] == nil then
                ip_segments[s[2]] = {s[1][1], s[1][2]}
            else
                ip_segments[s[2]][#ip_segments[s[2]]+1] = s[1][2]
            end
        end

        -- fill up polygons
        -- start with the external one
        polygons[#polygons+1] = {{{0, 0}, {1, 0}, {1, 1}, {0, 1}}, f, Tn[#polygons+1]}

        -- then draw all the other ones associated to the pairs
        for ip, p in ipairs(pairs) do
            -- add the segments coming from the corners
            local pol = M.copy(ip_segments[ip])
            local a1 = v_to_axis(p[1], a_nv)
            local a2 = v_to_axis(p[2], a_nv)
            local c1 = pol[1]
            local c2 = pol[#pol]
            if a1 == 3 and a2 == 3 then
                -- pol[#pol+1] = {c1[1], c2[2]}
                local alpha1 = math.atan2(c1[2], c1[1])
                local alpha2 = math.atan2(c2[2], c2[1])
                local beta = (alpha1 + alpha2)/2
                local l = 1/math.cos(alpha2 - beta)
                pol[#pol+1] = {l*math.cos(beta), l*math.sin(beta)}
            end
            if a1 <= 2 and a2 > 2 then
                -- pol[#pol+1] = {1, c2[2]}
                local alpha = math.atan2(c2[2], c2[1])
                local beta = alpha/2
                local l = 1/math.cos(alpha - beta)
                pol[#pol+1] = {l*math.cos(beta), l*math.sin(beta)}
                pol[#pol+1] = {1, 0}
            end
            if a1 <= 1 and a2 > 1 then
                pol[#pol+1] = {0, 0}
            end

            polygons[#polygons+1] = {pol, f, Tn[#polygons+1]}
        end
    end

    return polygons
end

local t = 0
function love.update(dt)
    t = t + dt

    if love.keyboard.isDown("escape") then
        love.event.quit()
    end
end


local colors = {
    [0] = {221/255, 221/255, 221/255},
    {148/255, 203/255, 236/255},
    {93/255, 168/255, 153/255},
    {220/255, 205/255, 125/255},
    {196/255, 106/255, 119/255}
}

local function coordToScreen(c, f)
    local cx = c[1]
    local cy = c[2]
    local sx = 400 * cx + 405
    local sy = sh - (400 * cy + 405)
    
    if f == 1 then
        return sx, sy
    elseif f == 2 then
        return sw - sx, sy
    elseif f == 3 then
        return sx, sh - sy
    elseif f == 4 then
        return sw - sx, sh - sy
    end
end

local function circleStencil()
    love.graphics.circle("fill", sw/2, sh/2, 400)
end

local pattern = {
    [0] = love.graphics.newCanvas(sw, sh),
    love.graphics.newCanvas(sw, sh),
    love.graphics.newCanvas(sw, sh),
    love.graphics.newCanvas(sw, sh),
    love.graphics.newCanvas(sw, sh)
}

local patternD = 40

local function less(x, y, z)
    return math.floor((x - z)/y)*y + z
end

local function more(x, y, z)
    return math.ceil((x - z)/y)*y + z
end

local function draw_polygons(polygons)
    love.graphics.setLineWidth(5)
    love.graphics.clear(1, 1, 1)
    
    for ipol = 1, #polygons do
        local pol = polygons[ipol][1]
        local f = polygons[ipol][2]
        local Tn = polygons[ipol][3]

        local spol = {}
        for _, c in ipairs(pol) do
            local sx, sy = coordToScreen(c, f)
            spol[#spol+1] = sx
            spol[#spol+1] = sy
        end
        love.graphics.stencil(
            function()
                love.graphics.circle("fill", sw/2, sh/2, 400)
                love.graphics.polygon("fill", spol)
            end,
            "increment")

        love.graphics.setStencilTest("greater", 1)
        love.graphics.setColor(1, 1, 1, 1)

        love.graphics.draw(pattern[Tn])

        love.graphics.setStencilTest()
    end

    love.graphics.stencil(
        function()
            love.graphics.circle("fill", sw/2, sh/2, 400)
        end,
        "replace", 1)

    love.graphics.setStencilTest("greater", 0)

    for ipol = 1, #polygons do
        local pol = polygons[ipol][1]
        local f = polygons[ipol][2]
        local Tn = polygons[ipol][3]

        local spol = {}
        for _, c in ipairs(pol) do
            local sx, sy = coordToScreen(c, f)
            spol[#spol+1] = sx
            spol[#spol+1] = sy
        end

        love.graphics.setColor(0, 0, 0)
        love.graphics.polygon("line", spol)
    end

    love.graphics.setStencilTest()

    love.graphics.setColor(0, 0, 0)
    love.graphics.circle("line", sw/2, sh/2, 400)
end

local filecanvas = love.graphics.newCanvas(sw, sh)

function love.load(arg)
    love.graphics.setLineWidth(2)
    
    love.graphics.setCanvas(pattern[0])
    love.graphics.clear(1, 1, 1)

    love.graphics.setCanvas(pattern[1])
    love.graphics.clear(1, 1, 1)
    love.graphics.setColor(0, 0, 0)
    for y1 = less(-sh, patternD, 0), more(sh, patternD, 0), patternD do
    -- for y1 = sh, -sw, -patternD do
        love.graphics.line(0, y1, sw - y1, sh)
    end
    -- for x1 = 0, sw, patternD do
    --     love.graphics.line(x1, 0, sw, sh - x1)
    -- end

    love.graphics.setCanvas(pattern[2])
    love.graphics.clear(1, 1, 1)
    love.graphics.setColor(1, 1, 1)
    love.graphics.draw(pattern[1])
    love.graphics.setColor(0, 0, 0)
    for y1 = less(0, patternD, sh), more(2*sh, patternD, sh), patternD do
        love.graphics.line(0, y1, y1, 0)
    end
    -- for x1 = 0, sw, patternD do
    --     love.graphics.line(x1, sh, sw, x1)
    -- end

    love.graphics.setCanvas(pattern[3])
    love.graphics.clear(1, 1, 1)
    love.graphics.setColor(1, 1, 1)
    love.graphics.draw(pattern[2])
    love.graphics.setColor(0, 0, 0)
    for x1 = less(0, patternD, sw/2), more(sh, patternD, sw/2), patternD do
        love.graphics.line(x1, 0, x1, sh)
    end

    love.graphics.setCanvas(pattern[4])
    love.graphics.clear(1, 1, 1)
    love.graphics.setColor(1, 1, 1)
    love.graphics.draw(pattern[3])
    love.graphics.setColor(0, 0, 0)
    for y1 = less(0, patternD, sh/2), more(sh, patternD, sh/2), patternD do
        love.graphics.line(0, y1, sw, y1)
    end

    love.graphics.setCanvas()

    -- n = {2,2,2,2,2,2}

    -- Arg1 = loadstring("return " .. string.gsub(string.gsub(arg[1], "\\[", "{"), "\\]", "}"))
    -- n = Arg1()

    local payload = arg[1]   -- or whichever position your string arrives in
    local data = json.decode(payload)

    local n = data.n
    local W = data.W
    local T = data.T

    local filename = arg[2]

    -- print(inspect(n))
    -- print(inspect(W))
    -- print(inspect(T))

    local fa_nv = {
        {n[1], n[2], n[3]},
        {n[1], n[5], n[6]},
        {n[4], n[2], n[6]},
        {n[4], n[5], n[3]}
    }

    local f_pairs = {}
    for f = 1, 4 do
        f_pairs[f] = dyck_pairs(W[f])
    end

    -- pprint(f_pairs)

    local ng = 0
    for e = 1, 6 do
        ng = ng + n[e]
    end
    ng = ng + 4

    local Tn = {}
    for g = 1, ng do
        Tn[g] = 0
    end
    for _, t in ipairs(T) do
        Tn[t.g] = #t.T/2
    end

    -- pprint(Tn)

    polygons = make_polygons(fa_nv, f_pairs, Tn)

    -- pprint(polygons)
    if filename then
        love.graphics.setCanvas({filecanvas, stencil=true})
        draw_polygons(polygons)
        love.graphics.setCanvas()
        local imagedata = filecanvas:newImageData()
        imagedata:encode("png", filename .. ".png")
        love.event.quit()
    end
end

function love.draw()
    draw_polygons(polygons)
end