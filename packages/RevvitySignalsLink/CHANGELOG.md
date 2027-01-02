# RevvitySignalsLink changelog

## v.next

* App: The header is u2's `AppHeader` (moved out of `@datagrok-libraries/utils`): the same icon, title, bullets, Learn more and rule
* core#3506: Search: Fixed `false` and `0` in a filter counting as empty: "= false" and "= 0" looked for entries without the field, and a similarity threshold of 0 turned into a substructure search
* core#3506: Search: Fixed a "between" filter without an upper bound sending an empty one after it is saved and loaded again

## 0.1.0 (WIP)

Integration with [Revvity Signals](https://revvitysignals.com/) registration system.