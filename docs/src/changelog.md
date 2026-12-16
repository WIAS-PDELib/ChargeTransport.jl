````@eval
using Markdown, ChargeTransport
Markdown.parse(read(joinpath(pkgdir(ChargeTransport), "CHANGELOG.md"), String))
````
