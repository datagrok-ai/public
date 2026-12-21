--name: LogTail
--input: string date {pattern: datetime}
--input: list<string> groups
--input: list<string> packages
--connection: System:Datagrok
--meta.cache: all
--meta.cache.invalidateOn: 0 0 * * *
with recursive selected_groups as (
  select id from groups
  where id = any(@groups)
  union
  select gr.child_id as id from selected_groups sg
  join groups_relations gr on sg.id = gr.parent_id
),
res AS (
select u.friendly_name as user, et.source, e.event_time, coalesce(e.description, et.friendly_name) as event_description,
 u.group_id as ugid, e.id
 from events e
inner join event_types et on e.event_type_id = et.id
left join users_sessions s on e.session_id = s.id
inner join users u on u.id = s.user_id
where @date(e.event_time)
)
select res.user, res.source, res.event_time,
  case when res.event_description like '%@%' and res.event_description not like 'Executing %' then (
    select string_agg(coalesce(n.name, case when m.t[1] = '@user' then res.user end, m.t[1]), '' order by m.ord)
    from regexp_matches(res.event_description, '@\w+|[^@]+|@', 'g') with ordinality as m(t, ord)
    left join lateral (
      select coalesce(u.friendly_name, g.friendly_name, en.friendly_name, en.name, nullif(v.value, 'null')) as name
      from event_parameter_values v
      join event_parameters p on p.id = v.parameter_id
      left join users u on u.id = v.value_uuid
      left join groups g on g.id = v.value_uuid
      left join entities en on en.id = v.value_uuid
      where v.event_id = res.id and '@' || p.name = m.t[1]
      limit 1) n on true
  ) else res.event_description end as event_description, res.ugid, res.id
from res, selected_groups sg
where res.ugid = sg.id
and res.event_time > now() at time zone 'utc' - interval '20 minutes'
order by res.event_time
--end

--name: LogEventParameters
--input: string eventId
--connection: System:Datagrok
select ep.name as param_name, epv.value
from event_parameters ep, event_parameter_values epv
where epv.event_id = @eventId
  and epv.parameter_id = ep.id
--end
