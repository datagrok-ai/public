//api: DG.StringColumn.getCategory, DG.StringColumn.categoryCount, DG.StringColumn.getCategoryIndex, DG.StringColumn.getCategories
// A string column keeps each distinct value (a category) once, sorted, and each row holds its category's index.
// Read one category, the count or an index without creating every distinct string.

const df = grok.data.demo.demog();
const race = df.col('race'); // a DG.StringColumn

console.log(`${race.categoryCount} distinct values`);
console.log(`The first one: ${race.getCategory(0)}`);

const asian = race.getCategoryIndex('Asian'); // -1 when absent
const indexes = race.getRawData(); // the row's category index
let count = 0;
for (let i = 0; i < df.rowCount; i++)
  if (indexes[i] === asian)
    count++;
console.log(`Asian: ${count} rows`);

// Every distinct value, when all of them are needed
console.log(race.getCategories());
