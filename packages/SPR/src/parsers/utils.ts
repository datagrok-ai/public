/** Returns the first line of `content`, treating CR, LF, and CRLF as line terminators.
 *  If no terminator is present, returns the whole string. Empty input returns ''. */
export function getFirstLine(content: string): string {
  if (!content) return '';
  let endIdx = content.indexOf('\n');
  const crIdx = content.indexOf('\r');
  if (crIdx !== -1 && (endIdx === -1 || crIdx < endIdx))
    endIdx = crIdx;
  return endIdx === -1 ? content : content.substring(0, endIdx);
}
