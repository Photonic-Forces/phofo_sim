{{ fullname | escape | underline }}

{% include "autosummary/defined_in.rst" %}

.. currentmodule:: {{ module }}

.. autoclass:: {{ objname }}
   :members:
   :member-order: bysource
{% set mine = class_members.get(fullname, {}) %}
{%- for heading, names in [("Methods", mine.get("methods", [])), ("Properties", mine.get("properties", []))] %}
{%- if names %}

   .. rubric:: {{ heading }}

   .. autosummary::
{% for item in names %}
      ~{{ objname }}.{{ item }}
{%- endfor %}
{% endif %}
{%- endfor %}
