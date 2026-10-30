-- GFREEPARK v06: compile main.tex and supplement.tex with LuaLaTeX (texlua build.lua).
local lfs=require('lfs')
local dir=(arg[0] or 'build.lua'):match('^(.*)/[^/]+$') or '.'
assert(lfs.chdir(dir))
local function q(s) return "'" .. s:gsub("'", "'\\''") .. "'" end
local cache=(os.getenv('TMPDIR') or '/tmp/'):gsub('/+$','')..'/gfreepark-lualatex-cache'
if not lfs.attributes(cache) then assert(lfs.mkdir(cache)) end
local bin=lfs.attributes('/Library/TeX/texbin/latexmk') and '/Library/TeX/texbin/' or ''
for _,doc in ipairs({'main','supplement'}) do
 local cmd='TEXMFVAR='..q(cache)..' TEXMFCACHE='..q(cache)..' '..q(bin..'latexmk')..' -lualatex -interaction=nonstopmode -halt-on-error -file-line-error '..doc..'.tex'
 local ok,kind,code=os.execute(cmd)
 assert(ok==true or ok==0,'LuaLaTeX failed: '..doc..' '..tostring(code))
 assert(lfs.attributes(doc..'.pdf'))
end
