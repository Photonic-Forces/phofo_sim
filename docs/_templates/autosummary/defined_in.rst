{%- set home = defined_in.get(fullname) %}
{%- if home %}
From :doc:`{{ home[0] }} </api/{{ home[0] }}>`. {{ home[1] }}
{% endif %}
