import Foundation
import PDFKit
guard let pdf = PDFDocument(url:URL(fileURLWithPath:CommandLine.arguments[1])),
      let s=pdf.string else {exit(1)}
let words=s.components(separatedBy:.whitespacesAndNewlines).joined()
for phrase in ["AuthorandAI-UseDisclosure.", "AndersHoulberg", "0009-0001-5943-3957", "anders@ainders.dk",
               "1.0290641700","1.0290843479","1.0290598173","1.0290801965",
               "0.1517073","1.517073","0.15pcm","4186884278","147636636947"] {
    if !words.contains(phrase){print("missing",phrase);exit(1)}
}
print("PASS PDFKit",pdf.pageCount,"pages, disclosure, identity, fine bounds and shift")
