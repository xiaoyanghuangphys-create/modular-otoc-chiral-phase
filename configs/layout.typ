#set document(title: "Modular dynamics at a Chern-insulator entanglement cut")
#set page(paper: "us-letter", margin: (x: 0.78in, top: 0.70in, bottom: 0.74in),
  header: context {if counter(page).get().first() > 1 {text(size:8pt,fill:rgb("#435764"))[MODULAR DYNAMICS AT AN ENTANGLEMENT CUT]}},
  footer: context align(right, text(size:8pt, fill:rgb("#435764"), counter(page).display("1"))))
#set text(font: ("Libertinus Serif","Times New Roman"), size: 10.4pt, lang: "en")
#set par(leading:.62em, justify:false)
#set figure(gap:7pt, numbering:none)
#show figure.caption: set text(size:9.1pt,fill:rgb("#283f49"))
#show figure.where(kind:image): set image(width: 94%)
#show link: set text(fill:rgb("#075d76"))
#show heading.where(level:1): set text(size:23pt, fill:rgb("#143f50"))
#show heading.where(level:2): set text(size:16pt, fill:rgb("#143f50"))
#show heading.where(level:3): set text(size:12pt, fill:rgb("#19576a"))
#show raw: set text(size:8.4pt)
#set table(inset: (x: 3pt,y: 3.5pt),stroke:none)
#show table: set text(size:8.6pt)
#show math.equation.where(block:true): it => layout(size => {
  let w = measure(it).width
  if w > size.width and w > 0pt { scale(x:size.width/w*100%, y:size.width/w*100%, reflow:true, it) } else { it }
})
#let horizontalrule = line(length:100%, stroke:0.5pt+rgb("#a0b2b6"))
