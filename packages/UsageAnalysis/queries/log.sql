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
and e.event_time > now() at time zone 'utc' - interval '20 minutes'
),
params as (
  select v.event_id,
    (array_agg(v.value_uuid) filter (where p.name = 'user'))[1] as user_id,
    (array_agg(v.value_uuid) filter (where p.name = 'entity'))[1] as entity_id,
    (array_agg(v.value_uuid) filter (where p.name = 'group'))[1] as group_id
  from event_parameter_values v
  join event_parameters p on p.id = v.parameter_id
  where v.event_id in (select id from res)
  group by v.event_id
)
select res.user, res.source, res.event_time,
  replace(replace(replace(res.event_description, '@user', coalesce(pu.friendly_name, res.user)),
    '@entity', coalesce(pe.friendly_name, '@entity')), '@group', coalesce(pg.friendly_name, '@group')) as event_description,
  res.ugid, res.id
from res
join selected_groups sg on res.ugid = sg.id
left join params p on p.event_id = res.id
left join users pu on pu.id = p.user_id
left join entities pe on pe.id = p.entity_id
left join entities pg on pg.id = p.group_id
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
