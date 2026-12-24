# Puts engine.js into the page, so NameCheck is one file that opens anywhere.
s=open('ui.html').read().replace('/*ENGINE*/',open('engine.js').read())
open('index.html','w').write(s)
