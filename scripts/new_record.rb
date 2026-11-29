#!/usr/bin/env ruby
# Adapted from Bayesian simple security games v0.1.0. See LICENSE.md.
require "fileutils"
require "securerandom"
require "time"
require "yaml"

kind, question = ARGV
kinds = %w[question attempt result review decision]
uuid = /\A[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}\z/
usage = "usage: ruby scripts/new_record.rb {#{kinds.join('|')}} NODE"
abort usage unless ARGV.length == 2 && kinds.include?(kind) && (question == "R" || question.match?(uuid))

Dir.chdir(File.expand_path("..", __dir__))
id = SecureRandom.uuid
record = {
  "schema" => 1,
  "id" => id,
  "kind" => kind,
  "title" => "",
  (kind == "question" ? "parent" : "question") => question,
  "at" => Time.now.utc.iso8601,
  "by" => [{ "id" => "", "roles" => [] }],
  "ai_use" => "unknown",
  "tools" => []
}

case kind
when "question"
  record["criterion"] = ""
when "attempt"
  record["phase"] = "started"
when "result"
  record["outcome"] = "partial"
when "review"
  record.merge!("target" => "", "verdict" => "supports", "criterion_revision" => question, "verification" => "")
when "decision"
  record.merge!("action" => "", "basis" => [])
end

FileUtils.mkdir_p("records")
path = "records/#{id}.md"
File.open(path, File::WRONLY | File::CREAT | File::EXCL) do |file|
  file.write(record.to_yaml + "---\n\n")
end
puts "#{path}\nFill in the header and Markdown body, then run ruby scripts/build_map.rb."
